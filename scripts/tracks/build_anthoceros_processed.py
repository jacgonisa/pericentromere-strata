#!/usr/bin/env python3
"""Build A. agrestis AagrOXFv2 genomic and epigenetic window tracks.

Inputs (raw/anthoceros_agrestis/): New Phytologist Dataset S3 gene BED, Dataset S1 TE GFF3, and the
GEO GSE218880 processed files in geo_GSE218880/processed/ (CG/CHG bedGraphs, H3K9me1/H3K27me3/H3K4me3
log2-ratio bigWigs). Outputs (scratch/anthoceros_agrestis_aagrOXFv2/): 100-kb window beds gene, TE,
mCG, mCHG, H3K9me1, H3K27me3, H3K4me3, plus chrom.sizes and midpoints.tsv (scaffold-midpoint proxy).
"""

import gzip
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyBigWig

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "raw" / "anthoceros_agrestis"
GEO = RAW / "geo_GSE218880" / "processed"
OUT = ROOT / "scratch" / "anthoceros_agrestis_aagrOXFv2"
WINDOW = 100_000
GENES = RAW / "NPH-240-2085-s006.PCG_cluster_assignment.bed"
TES = RAW / "NPH-240-2085-s001.TE_annotation.gff3"
CHIP = {
    "H3K9me1": "*H3K9me1*.log2r_uniq.bw",
    "H3K27me3": "*H3K27me3*.log2r_uniq.bw",
    "H3K4me3": "*H3K4me3*.log2r_uniq.bw",
}
METH = {"mCG": "*_mincov4_CG.bedGraph.gz", "mCHG": "*_mincov4_CHG.bedGraph.gz"}


def files(pattern, expected=2):
    found = sorted(GEO.glob(pattern))
    if len(found) != expected:
        raise RuntimeError(f"Expected {expected} files for {pattern}, found {found}")
    return found


def sizes_and_windows():
    with pyBigWig.open(str(files(CHIP["H3K9me1"])[0])) as bw:
        sizes = {c: n for c, n in bw.chroms().items() if c.startswith("AnagrOXF.S")}
    expected = {f"AnagrOXF.S{i}" for i in range(1, 7)}
    if set(sizes) != expected:
        raise RuntimeError(f"Unexpected chromosome set: {sorted(sizes)}")
    sizes = dict(sorted(sizes.items(), key=lambda x: int(x[0].split("S")[-1])))
    windows = {
        c: [(s, min(s + WINDOW, n)) for s in range(0, n, WINDOW)]
        for c, n in sizes.items()
    }
    return sizes, windows


def merge(intervals):
    result = []
    for start, end in sorted(intervals):
        if end <= start:
            continue
        if not result or start > result[-1][1]:
            result.append([start, end])
        else:
            result[-1][1] = max(result[-1][1], end)
    return result


def gene_intervals(sizes):
    data = defaultdict(list)
    with GENES.open() as handle:
        for line in handle:
            f = line.rstrip().split("\t")
            if len(f) >= 3 and f[0] in sizes:
                data[f[0]].append((max(0, int(float(f[1]))), min(sizes[f[0]], int(float(f[2])))))
    return {c: merge(data[c]) for c in sizes}


def te_intervals(sizes):
    data = defaultdict(list)
    with TES.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip().split("\t")
            if len(f) >= 5 and f[0] in sizes:
                data[f[0]].append((max(0, int(f[3]) - 1), min(sizes[f[0]], int(f[4]))))
    return {c: merge(data[c]) for c in sizes}


def occupancy(windows, intervals):
    result = {}
    for chrom, wins in windows.items():
        covered = np.zeros(len(wins))
        for start, end in intervals.get(chrom, []):
            for i in range(start // WINDOW, min((end - 1) // WINDOW + 1, len(wins))):
                ws, we = wins[i]
                covered[i] += max(0, min(end, we) - max(start, ws))
        result[chrom] = covered / np.array([e - s for s, e in wins])
    return result


def methylation(paths, windows):
    replicates = []
    for path in paths:
        sums = {c: np.zeros(len(w)) for c, w in windows.items()}
        counts = {c: np.zeros(len(w), dtype=np.int64) for c, w in windows.items()}
        with gzip.open(path, "rt") as handle:
            for line in handle:
                f = line.rstrip().split("\t")
                if len(f) < 4 or f[0] not in windows:
                    continue
                i = int(f[1]) // WINDOW
                if i < len(sums[f[0]]):
                    sums[f[0]][i] += float(f[3])
                    counts[f[0]][i] += 1
        replicates.append({
            c: np.divide(sums[c], counts[c], out=np.full(len(sums[c]), np.nan), where=counts[c] > 0)
            for c in windows
        })
    return {c: np.nanmean(np.vstack([r[c] for r in replicates]), axis=0) for c in windows}


def chip(paths, windows):
    replicates = []
    for path in paths:
        bw = pyBigWig.open(str(path))
        values = {}
        for chrom, wins in windows.items():
            vals = [bw.stats(chrom, s, e, type="mean", exact=True)[0] for s, e in wins]
            values[chrom] = np.array([np.nan if v is None else v for v in vals])
        bw.close()
        replicates.append(values)
    return {
        c: np.maximum(np.nanmean(np.vstack([r[c] for r in replicates]), axis=0), 0)
        for c in windows
    }


def write_track(path, windows, values):
    with path.open("w") as handle:
        for chrom, wins in windows.items():
            for (start, end), value in zip(wins, values[chrom]):
                text = "nan" if not math.isfinite(value) else f"{value:.8f}"
                handle.write(f"{chrom}\t{start}\t{end}\t{text}\n")


def genome_fraction(values, windows):
    total = used = 0.0
    for chrom, wins in windows.items():
        lengths = np.array([e - s for s, e in wins])
        used += np.nansum(values[chrom] * lengths)
        total += lengths.sum()
    return used / total


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sizes, windows = sizes_and_windows()
    tracks = {
        "gene": occupancy(windows, gene_intervals(sizes)),
        "TE": occupancy(windows, te_intervals(sizes)),
    }
    for name, pattern in METH.items():
        tracks[name] = methylation(files(pattern), windows)
    for name, pattern in CHIP.items():
        tracks[name] = chip(files(pattern), windows)
    (OUT / "chrom.sizes").write_text("".join(f"{c}\t{n}\n" for c, n in sizes.items()))
    (OUT / "midpoints.tsv").write_text(
        "chrom\tcen_start\tcen_end\n" +
        "".join(f"{c}\t{n // 2}\t{n // 2 + 1}\n" for c, n in sizes.items())
    )
    for name, values in tracks.items():
        write_track(OUT / f"{name}.bed", windows, values)
    print(f"Wrote {len(tracks)} tracks for {len(sizes)} chromosomes to {OUT}")
    print(f"Chromosome-scale span: {sum(sizes.values()):,} bp")
    print(f"Gene occupancy: {genome_fraction(tracks['gene'], windows):.4f}")
    print(f"TE occupancy: {genome_fraction(tracks['TE'], windows):.4f}")


if __name__ == "__main__":
    main()
