#!/usr/bin/env python3
"""Build Rosa canina TE coverage from the user-provided EDTA intact GFF3.

Inputs: raw/rosa_canina/rosCan_4n.fasta.mod.EDTA.intact.gff3 (top-level records only),
scratch/rcanina/chrom_name_map.tsv and windows.bed (from build_rosa_canina_simple.sh).
Outputs: scratch/rcanina/te_edta_intact.bed and tecov.bed (per-window TE fraction).
"""
from pathlib import Path
import csv
import subprocess

ROOT = Path(__file__).resolve().parents[2]
scratch = ROOT / "scratch" / "rcanina"
raw = ROOT / "raw" / "rosa_canina"
gff = raw / "rosCan_4n.fasta.mod.EDTA.intact.gff3"
name_map_path = scratch / "chrom_name_map.tsv"
windows = scratch / "windows.bed"
te_bed = scratch / "te_edta_intact.bed"
tecov = scratch / "tecov.bed"

if not gff.exists():
    raise SystemExit(f"missing {gff}")
if not name_map_path.exists():
    raise SystemExit(f"missing {name_map_path}")
if not windows.exists():
    raise SystemExit(f"missing {windows}")

name_to_accession = {}
with name_map_path.open(newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        name_to_accession[row["name"]] = row["accession"]

rows = []
with gff.open() as handle:
    for line in handle:
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        attrs = fields[8]
        # Keep top-level intact EDTA elements only; child LTR/TSD rows would double-count.
        if "Parent=" in attrs:
            continue
        chrom = name_to_accession.get(fields[0])
        if not chrom:
            continue
        start = max(int(fields[3]) - 1, 0)
        end = int(fields[4])
        if end > start:
            rows.append((chrom, start, end))

rows.sort(key=lambda row: (row[0], row[1], row[2]))
with te_bed.open("w") as out:
    for row in rows:
        out.write(f"{row[0]}\t{row[1]}\t{row[2]}\n")

with tecov.open("w") as out:
    coverage = subprocess.run(
        ["bedtools", "coverage", "-a", str(windows), "-b", str(te_bed)],
        check=True,
        text=True,
        capture_output=True,
    )
    for line in coverage.stdout.splitlines():
        fields = line.split("\t")
        out.write("\t".join([fields[0], fields[1], fields[2], fields[6]]) + "\n")

print(f"wrote {te_bed} ({len(rows)} top-level EDTA intact elements)")
print(f"wrote {tecov}")
