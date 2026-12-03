#!/usr/bin/env python3
"""TRASH arrays (scratch/<sp>/trash/<sp>_arrays.csv, code/annotation/trash.sh) -> data/trash_arrays/<sp>.bed.gz, the
tandem arrays the pericentromere calls use (code/calls/species.tsv: prep.py --tan), one row per array, no header:

  chromosome, start (0-based), end, period, TRASH class, number of repeats

period = TRASH's median repeat width of the array (top_N, its most frequent width, when the median is missing), so
the monomer-period bands in code/calls/species.tsv pick the centromeric satellite. Rows on chromosomes outside
scratch/<sp>/windows.bed are dropped.

  luzula  the DToL centromere-atlas TRASH run of the same assembly (GCA_946800325.1, same TRASH version and
          parameters) as scratch/luzula/trash/GCA_946800325.1_arrays.csv; its GenBank accessions are renamed to the
          profiles' chrN through the NCBI assembly report (scratch/luzula/trash/GCA_946800325.1.assembly_report.txt,
          SUPER_N -> chrN).
Usage: code/annotation/trash_arrays.py SP [SP ...]
"""
import csv, gzip, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def names_for(sp):
    """{seqID in the TRASH table: chromosome name in the profiles}, or None to keep the names."""
    if sp != "luzula":
        return None
    m = {}
    for line in open(ROOT / "scratch/luzula/trash/GCA_946800325.1.assembly_report.txt"):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[0].startswith("SUPER_") and f[0][6:].isdigit():
            m[f[4]] = "chr" + f[0][6:]
    return m


def main(species):
    for sp in species:
        src = ROOT / "scratch" / sp / "trash" / (("GCA_946800325.1" if sp == "luzula" else sp) + "_arrays.csv")
        names = names_for(sp)
        chroms = {line.split("\t")[0] for line in open(ROOT / "scratch" / sp / "windows.bed")}
        rows = []
        with open(src, newline="") as fi:
            for r in csv.DictReader(fi):
                c = names.get(r["seqID"]) if names is not None else r["seqID"]
                if c is None or c not in chroms:
                    continue
                per = r.get("median_repeat_width") or ""
                per = float(per) if per not in ("", "NA") else float(r["top_N"])
                rows.append((c, int(r["start"]) - 1, int(r["end"]), per, r["class"], r.get("repeats_number", "")))
        rows.sort(key=lambda x: (x[0], x[1]))
        out = ROOT / "data" / "trash_arrays" / f"{sp}.bed.gz"
        out.parent.mkdir(exist_ok=True)
        with gzip.GzipFile(out, "wb", mtime=0) as fo:
            for c, s, e, per, cls, n in rows:
                fo.write(f"{c}\t{s}\t{e}\t{per:g}\t{cls}\t{n}\n".encode())
        print(f"[{sp}] {len(rows)} arrays, {sum(r[2] - r[1] for r in rows) / 1e6:.2f} Mb -> {out.relative_to(ROOT)}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
