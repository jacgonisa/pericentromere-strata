#!/usr/bin/env python3
"""Classified TE annotation -> scratch/<sp>/te_edta.gff3.gz on the profiles' chromosome names, the --te input of
code/calls/prep.py for the genomes whose settings (code/calls/species.tsv) name that file.

One row per element: the structural parts of intact elements (repeat_region parents, long_terminal_repeat,
target_site_duplication; class "part" in the atlas tables) and non-LTR child rows are dropped, so an intact LTR
retrotransposon counts once, as its LTR-typed row.

  rcanina   raw/rosa_canina/rosCan_4n.fasta.mod.EDTA.intact.gff3: EDTA intact elements of the S27 assembly's R3, R4,
            S1_h1 and S2 subgenomes (28 of its 35 chromosomes), obtained from the authors; names via
            scratch/rcanina/chrom_name_map.tsv (code/tracks/). The seven S1_h2 chromosomes have no rows and are
            dropped by prep.py --te-chroms-only.
  luzula    EDTA of the same assembly (lpLuzSylv1.1) in the DToL centromere atlas (Zenodo 10.5281/zenodo.24087910),
            compact table raw/zenodo_24087910/compact/lpLuzSylv1.1/te.parquet; column 3 = the atlas class
            (LTR_Copia, LTR_Gypsy, LTR_other, DNA_TIR, Helitron, LINE, Unknown); SUPER_N -> chrN.
  other sp  data/te_annotations/<sp>.EDTA.TEanno.gff3.gz (EDTA run here, code/annotation/edta.sh).
Usage: code/calls/te_gff.py SP [SP ...]
"""
import csv, gzip, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ATLAS = ROOT / "raw" / "zenodo_24087910" / "compact"
LTR = re.compile(r"(?i)^(?!.*non[-_]?LTR).*LTR")
PARTS = {"repeat_region", "long_terminal_repeat", "target_site_duplication", "part"}


def gff_rows(path):
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fi:
        for line in fi:
            f = line.rstrip("\n").split("\t")
            if not line.startswith("#") and len(f) >= 9:
                yield f


def source(sp):
    """(source label, {seqid in source: chromosome name in the tracks}, iterator of GFF field lists)"""
    if sp == "rcanina":
        m = csv.DictReader(open(ROOT / "scratch/rcanina/chrom_name_map.tsv"), delimiter="\t")
        p = ROOT / "raw/rosa_canina/rosCan_4n.fasta.mod.EDTA.intact.gff3"
        return p.name, {r["name"]: r["accession"] for r in m}, gff_rows(p)
    if sp == "luzula":
        import pyarrow.parquet as pq
        t = pq.read_table(ATLAS / "lpLuzSylv1.1/te.parquet", columns=["q", "s", "e", "cls"]).to_pandas()
        rows = ([q, "edta", c, str(s), str(e), ".", "+", ".", f"ID=te{i}"]
                for i, (q, s, e, c) in enumerate(zip(t.q, t.s, t.e, t.cls), 1))
        return "atlas lpLuzSylv1.1/te.parquet", {q: q.replace("SUPER_", "chr") for q in t.q.unique()}, rows
    p = ROOT / "data" / "te_annotations" / f"{sp}.EDTA.TEanno.gff3.gz"   # chromosome names already restored
    rows = list(gff_rows(p))
    return p.name, {f[0]: f[0] for f in rows}, iter(rows)


def main(species):
    for sp in species:
        label, names, rows = source(sp)
        out = ROOT / "scratch" / sp / "te_edta.gff3.gz"
        n, kept, seen = 0, {}, set()
        with gzip.open(out, "wt") as fo:
            fo.write("##gff-version 3\n")
            for f in rows:
                if f[0] not in names or f[2] in PARTS:
                    continue
                if "Parent=" in f[8] and not LTR.search(f[2]):
                    continue
                n += 1
                kept[f[2]] = kept.get(f[2], 0) + 1
                f[0] = names[f[0]]
                seen.add(f[0])
                fo.write("\t".join(f) + "\n")
        nltr = sum(v for k, v in kept.items() if LTR.search(k))
        print(f"[{sp}] {label}: {n} elements ({nltr} LTR-typed) on {len(seen)} of {len(names)} sequences -> "
              f"{out.relative_to(ROOT)}")
        print("   " + ", ".join(f"{k} {v}" for k, v in sorted(kept.items(), key=lambda x: -x[1])))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
