#!/usr/bin/env python3
"""Build Aristolochia fimbriata TEL->CEN tracks from deposited T2T resources.

Inputs are the Figshare T2T FASTA/GFF3, the Genome Biology supplementary
workbook, and the EDTA TE annotation supplied as Afi-T2T-edta.gff.zip, all in
raw/aristolochia_fimbriata/ (AfiT2T_1.fa, AfiT2T_gene.gff3, 13059_2026_4014_MOESM2_ESM.xlsx,
Afi_T2T.fa.mod.EDTA.TEanno.gff3). Outputs: scratch/afimbriata/{genome.fa,chrom.sizes,windows.bed,
gc,genecov,tecov,satcov,censatcov}.bed + tan_arrays.bed (FasTAN), data/centromeres/afimbriata.tsv
(Table S3 CEN34 regions), data/profiles/afimbriata.tsv and a provenance list data_avail/afimbriata.tsv.
"""
from __future__ import annotations

import csv
import gzip
import re
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "raw" / "aristolochia_fimbriata"
SCRATCH = ROOT / "scratch" / "afimbriata"
TRACKS = ROOT / "tracks"
CEN_DIR = ROOT / "config" / "centromeres"
FASTAN = "FasTAN"   # on PATH
TANBED = "tanbed"   # on PATH
TE_GFF = RAW / "Afi_T2T.fa.mod.EDTA.TEanno.gff3"

SPECIES = "afimbriata"
WINDOW = 100_000
NBINS = 100
CHROMS = [f"chr{chrom_index}" for chrom_index in range(1, 8)]
CEN34_MIN_PERIOD = 30
CEN34_MAX_PERIOD = 38


def read_fasta_selected(infile: Path, outfile: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with open(infile) as source, open(outfile, "w") as dest:
        current_name = None
        current_chunks: list[str] = []
        for line in source:
            if line.startswith(">"):
                if current_name in CHROMS:
                    sequence = "".join(current_chunks).upper()
                    sizes[current_name] = len(sequence)
                    dest.write(f">{current_name}\n")
                    for offset in range(0, len(sequence), 80):
                        dest.write(sequence[offset : offset + 80] + "\n")
                current_name = line[1:].strip().split()[0]
                current_chunks = []
            else:
                current_chunks.append(line.strip())
        if current_name in CHROMS:
            sequence = "".join(current_chunks).upper()
            sizes[current_name] = len(sequence)
            dest.write(f">{current_name}\n")
            for offset in range(0, len(sequence), 80):
                dest.write(sequence[offset : offset + 80] + "\n")
    missing = [chrom for chrom in CHROMS if chrom not in sizes]
    if missing:
        raise RuntimeError(f"Missing chromosomes in FASTA: {missing}")
    return sizes


def iter_fasta(infile: Path):
    current_name = None
    current_chunks: list[str] = []
    with open(infile) as handle:
        for line in handle:
            if line.startswith(">"):
                if current_name is not None:
                    yield current_name, "".join(current_chunks).upper()
                current_name = line[1:].strip().split()[0]
                current_chunks = []
            else:
                current_chunks.append(line.strip())
        if current_name is not None:
            yield current_name, "".join(current_chunks).upper()


def make_windows(sizes: dict[str, int]) -> pd.DataFrame:
    rows = []
    for chrom in CHROMS:
        chrom_size = sizes[chrom]
        for start in range(0, chrom_size, WINDOW):
            rows.append((chrom, start, min(start + WINDOW, chrom_size)))
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def coverage_fraction(windows: pd.DataFrame, intervals: dict[str, list[tuple[int, int]]]) -> np.ndarray:
    values = np.zeros(len(windows), dtype=float)
    row_offset = 0
    for chrom in CHROMS:
        chrom_windows = windows[windows["chrom"] == chrom]
        diff = np.zeros(len(chrom_windows) + 1, dtype=np.int64)
        for start, end in intervals.get(chrom, []):
            first_window = max(0, start // WINDOW)
            last_window = min(len(chrom_windows) - 1, (end - 1) // WINDOW)
            for window_index in range(first_window, last_window + 1):
                window_start = int(chrom_windows.iloc[window_index]["start"])
                window_end = int(chrom_windows.iloc[window_index]["end"])
                overlap = max(0, min(end, window_end) - max(start, window_start))
                if overlap:
                    values[row_offset + window_index] += overlap / (window_end - window_start)
        row_offset += len(chrom_windows)
    return np.clip(values, 0, 1)


def merge_intervals(intervals: dict[str, list[tuple[int, int]]]) -> dict[str, list[tuple[int, int]]]:
    merged: dict[str, list[tuple[int, int]]] = {}
    for chrom, chrom_intervals in intervals.items():
        out: list[list[int]] = []
        for start, end in sorted(chrom_intervals):
            if end <= start:
                continue
            if not out or start > out[-1][1]:
                out.append([start, end])
            else:
                out[-1][1] = max(out[-1][1], end)
        merged[chrom] = [(start, end) for start, end in out]
    return merged


def parse_genes(gff3: Path) -> dict[str, list[tuple[int, int]]]:
    genes: dict[str, list[tuple[int, int]]] = defaultdict(list)
    opener = gzip.open if gff3.suffix == ".gz" else open
    with opener(gff3, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5 or fields[2] != "mRNA" or fields[0] not in CHROMS:
                continue
            genes[fields[0]].append((int(fields[3]) - 1, int(fields[4])))
    return merge_intervals(genes)


def parse_te_annotation(gff3: Path) -> dict[str, list[tuple[int, int]]]:
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    opener = gzip.open if gff3.suffix == ".gz" else open
    with opener(gff3, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[0] not in CHROMS:
                continue
            # EDTA GFF3 contains child LTR/TSD features under parent TE records.
            # Use top-level records only so coverage is not inflated by nested children.
            if "Parent=" in fields[8]:
                continue
            intervals[fields[0]].append((int(fields[3]) - 1, int(fields[4])))
    return merge_intervals(intervals)


def write_bed(path: Path, windows: pd.DataFrame, values: np.ndarray) -> None:
    with open(path, "w") as handle:
        for row, value in zip(windows.itertuples(index=False), values):
            handle.write(f"{row.chrom}\t{row.start}\t{row.end}\t{value:.6g}\n")


def write_sizes(path: Path, sizes: dict[str, int]) -> None:
    with open(path, "w") as handle:
        for chrom in CHROMS:
            handle.write(f"{chrom}\t{sizes[chrom]}\n")


def extract_centromeres(workbook: Path) -> pd.DataFrame:
    table = pd.read_excel(workbook, sheet_name="S3", header=None)
    rows = []
    in_centromere_block = False
    for _, row in table.iterrows():
        label = str(row.iloc[0]).strip()
        if label.startswith("Centromere repeat regions"):
            in_centromere_block = True
            continue
        if in_centromere_block and label == "Chr":
            continue
        if in_centromere_block and label not in CHROMS:
            break
        if in_centromere_block and label in CHROMS:
            rows.append(
                {
                    "chrom": label,
                    "cen_start": int(row.iloc[1]),
                    "cen_end": int(row.iloc[2]),
                    "source": "published_repeat_rich_CEN34_region",
                }
            )
    if len(rows) != len(CHROMS):
        raise RuntimeError(f"Expected 7 centromeres from Table S3, got {len(rows)}")
    return pd.DataFrame(rows)


def run_fastan(genome: Path, tan_arrays: Path) -> None:
    if tan_arrays.exists() and tan_arrays.stat().st_size > 0:
        return
    for stale in [SCRATCH / "tan.1aln", SCRATCH / "tan.1idx"]:
        stale.unlink(missing_ok=True)
    subprocess.run([str(FASTAN), "-T8", genome.name, "tan"], check=True, cwd=SCRATCH)
    with open(tan_arrays, "w") as dest:
        tanbed = subprocess.run(
            [str(TANBED), str(SCRATCH / "tan.1aln")],
            check=True,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
        )
        for line in tanbed.stdout.splitlines():
            fields = line.split("\t")
            if len(fields) < 5:
                continue
            chrom = fields[0].split()[0]
            if chrom in CHROMS:
                dest.write(f"{chrom}\t{fields[1]}\t{fields[2]}\t{fields[3]}\t{fields[4]}\n")


def parse_tandem_intervals(tan_arrays: Path, min_period: int, max_period: int) -> dict[str, list[tuple[int, int]]]:
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with open(tan_arrays) as handle:
        for line in handle:
            chrom, start, end, period, *_ = line.rstrip("\n").split("\t")
            period_value = int(float(period))
            if chrom in CHROMS and min_period <= period_value <= max_period:
                intervals[chrom].append((int(start), int(end)))
    return intervals


def build_tracks(windows: pd.DataFrame, sizes: dict[str, int], centromeres: pd.DataFrame) -> pd.DataFrame:
    rows = []
    centromere_midpoints = {
        row.chrom: (float(row.cen_start) + float(row.cen_end)) / 2.0
        for row in centromeres.itertuples(index=False)
    }
    track_specs = [
        ("gene", "genecov.bed"),
        ("TE", "tecov.bed"),
        ("satellite", "satcov.bed"),
        ("GC", "gc.bed"),
    ]
    merged = windows.copy()
    for feature, filename in track_specs:
        values = []
        with open(SCRATCH / filename) as handle:
            for line in handle:
                values.append(float(line.rstrip("\n").split("\t")[3]))
        merged[feature] = values

    merged = merged[merged["chrom"].isin(centromere_midpoints)].copy()
    midpoints = (merged["start"].to_numpy() + merged["end"].to_numpy()) / 2.0
    cen_mid = merged["chrom"].map(centromere_midpoints).to_numpy(dtype=float)
    chrom_sizes = merged["chrom"].map(sizes).to_numpy(dtype=float)
    left_arm = midpoints <= cen_mid
    xcoord = np.where(left_arm, midpoints / cen_mid, (chrom_sizes - midpoints) / (chrom_sizes - cen_mid))
    merged["x"] = np.clip(xcoord, 0, 1)
    merged["bin"] = np.minimum((merged["x"] * NBINS).astype(int), NBINS - 1)

    for feature, _ in track_specs:
        grouped = merged.groupby("bin")[feature].mean().reindex(range(NBINS))
        values = grouped.to_numpy(dtype=float)
        finite = values[np.isfinite(values)]
        if len(finite) and np.nanmax(values) > np.nanmin(values):
            relative = (values - np.nanmin(values)) / (np.nanmax(values) - np.nanmin(values))
        else:
            relative = np.zeros_like(values)
        for bin_index in range(NBINS):
            rows.append(
                {
                    "species": SPECIES,
                    "bin": bin_index,
                    "x": (bin_index + 0.5) / NBINS,
                    "feature": feature,
                    "value": values[bin_index],
                    "relative": relative[bin_index],
                }
            )
    return pd.DataFrame(rows)


def write_manifest() -> None:
    manifest = ROOT / "data_avail" / f"{SPECIES}.tsv"
    manifest.parent.mkdir(exist_ok=True)
    rows = [
        ["10.6084/m9.figshare.29045354.v1", "Genome", "AfiT2T_1.fa T2T assembly; chr1-chr7 used; organellar contigs excluded", "Centromere organization and epigenetic regulation in Aristolochia fimbriata"],
        ["10.6084/m9.figshare.29045354.v1", "Gene annotation", "AfiT2T_gene.gff3; mRNA records used as gene intervals", "Centromere organization and epigenetic regulation in Aristolochia fimbriata"],
        ["10.1186/s13059-026-04014-0 Table S3", "Centromere intervals", "Published repeat-rich CEN34 regions extracted from Supplementary Table S3", "Centromere organization and epigenetic regulation in Aristolochia fimbriata"],
        ["FasTAN", "Derived satellite track", "FasTAN run locally; 30-38 bp arrays retained as CEN34 satellite signal", "Local derived track"],
        ["Afi-T2T-edta.gff.zip", "Transposon annotation", "Afi_T2T.fa.mod.EDTA.TEanno.gff3 supplied locally; top-level EDTA features merged and used for the plotted TE coverage track", "Author-provided/local EDTA annotation"],
    ]
    with open(manifest, "w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["accession", "data_type", "status", "source"])
        writer.writerows(rows)


def main() -> None:
    SCRATCH.mkdir(parents=True, exist_ok=True)
    TRACKS.mkdir(exist_ok=True)
    CEN_DIR.mkdir(parents=True, exist_ok=True)

    genome = SCRATCH / "genome.fa"
    sizes = read_fasta_selected(RAW / "AfiT2T_1.fa", genome)
    write_sizes(SCRATCH / "chrom.sizes", sizes)
    windows = make_windows(sizes)
    windows.to_csv(SCRATCH / "windows.bed", sep="\t", header=False, index=False)

    gc_values = []
    for chrom, sequence in iter_fasta(genome):
        if chrom not in CHROMS:
            continue
        for start in range(0, len(sequence), WINDOW):
            window_sequence = sequence[start : start + WINDOW]
            bases = window_sequence.count("A") + window_sequence.count("C") + window_sequence.count("G") + window_sequence.count("T")
            gc_values.append((window_sequence.count("G") + window_sequence.count("C")) / bases if bases else 0.0)
    write_bed(SCRATCH / "gc.bed", windows, np.array(gc_values, dtype=float))

    gene_values = coverage_fraction(windows, parse_genes(RAW / "AfiT2T_gene.gff3"))
    write_bed(SCRATCH / "genecov.bed", windows, gene_values)

    te_intervals = parse_te_annotation(TE_GFF)
    te_values = coverage_fraction(windows, te_intervals)
    write_bed(SCRATCH / "tecov.bed", windows, te_values)

    tan_arrays = SCRATCH / "tan_arrays.bed"
    run_fastan(genome, tan_arrays)
    satellite_values = coverage_fraction(
        windows,
        parse_tandem_intervals(tan_arrays, CEN34_MIN_PERIOD, CEN34_MAX_PERIOD),
    )
    write_bed(SCRATCH / "satcov.bed", windows, satellite_values)
    write_bed(SCRATCH / "censatcov.bed", windows, satellite_values)

    centromeres = extract_centromeres(RAW / "13059_2026_4014_MOESM2_ESM.xlsx")
    centromeres.to_csv(CEN_DIR / f"{SPECIES}.tsv", sep="\t", index=False)

    tracks = build_tracks(windows, sizes, centromeres)
    tracks.to_csv(TRACKS / f"{SPECIES}.tsv", sep="\t", index=False)
    write_manifest()

    total_sat = satellite_values.sum() * WINDOW
    total_te = te_values.sum() * WINDOW
    print(f"wrote {TRACKS / f'{SPECIES}.tsv'}")
    print(f"wrote {CEN_DIR / f'{SPECIES}.tsv'}")
    print(f"CEN34 FASTAN bp approx: {total_sat:,.0f}")
    print(f"EDTA TE bp approx: {total_te:,.0f}")


if __name__ == "__main__":
    main()
