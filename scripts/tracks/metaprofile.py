#!/usr/bin/env python3
"""Fold per-window genomic tracks into a single TEL->CEN meta-profile.

For each chromosome we split at the centromere midpoint into two arms, orient
both telomere(0)->centromere(1), normalise arm length to [0,1], rebin into a
fixed number of bins, and average every feature across all arms/chromosomes.
Each feature is then min-max scaled to [0,1] ("relative value"), matching the
review figure style.

Inputs (all per species, in <dir>):
  <dir>/<track>.bed  : BED3 + value column for each track (chrom,start,end,value)
  --sizes  genome.fa.fai (chrom <tab> length ...)
  --cen    centromeres tsv (chrom <tab> cen_start <tab> cen_end), header optional

Output: a long tsv (bin, x, feature, value) to stdout or --out.
"""
import argparse, sys
import numpy as np
import pandas as pd

def load_track(path, name):
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["chrom", "start", "end", name],
                     dtype={"chrom": str})
    df[name] = pd.to_numeric(df[name], errors="coerce")
    return df

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--sizes", required=True)
    ap.add_argument("--cen", required=True)
    ap.add_argument("--tracks", required=True,
                    help="comma list of track:file (file relative to --dir)")
    ap.add_argument("--nbins", type=int, default=100)
    ap.add_argument("--species", required=True)
    ap.add_argument("--out", default="-")
    args = ap.parse_args()

    sizes = {}
    for line in open(args.sizes):
        f = line.split("\t")
        sizes[f[0]] = int(f[1])

    cen = pd.read_csv(args.cen, sep="\t", dtype={0: str}, comment="#", header=None)
    # tolerate a header row
    if str(cen.iloc[0, 1]).strip().isdigit() is False:
        cen = cen.iloc[1:]
    cen.columns = ["chrom", "cen_start", "cen_end"] + list(cen.columns[3:])
    cen["cen_mid"] = (cen["cen_start"].astype(float) + cen["cen_end"].astype(float)) / 2.0
    cen_mid = dict(zip(cen["chrom"].astype(str), cen["cen_mid"]))

    # merge all tracks on (chrom,start,end)
    base = None
    feats = []
    for spec in args.tracks.split(","):
        name, fname = spec.split(":")
        feats.append(name)
        t = load_track(f"{args.dir}/{fname}", name)
        base = t if base is None else base.merge(t, on=["chrom", "start", "end"], how="outer")

    base = base[base["chrom"].isin(cen_mid)].copy()
    base["mid"] = (base["start"] + base["end"]) / 2.0
    base["cmid"] = base["chrom"].map(cen_mid)
    base["clen"] = base["chrom"].map(sizes)

    # x = normalised telomere(0)->centromere(1) position, folding both arms
    left = base["mid"] <= base["cmid"]
    x = np.where(left,
                 base["mid"] / base["cmid"],
                 (base["clen"] - base["mid"]) / (base["clen"] - base["cmid"]))
    base["x"] = np.clip(x, 0, 1)

    nb = args.nbins
    base["bin"] = np.minimum((base["x"] * nb).astype(int), nb - 1)

    rows = []
    for feat in feats:
        g = base.groupby("bin")[feat].mean()
        g = g.reindex(range(nb))
        vals = g.values.astype(float)
        # min-max scale to [0,1] ignoring NaN
        vmin, vmax = np.nanmin(vals), np.nanmax(vals)
        rel = (vals - vmin) / (vmax - vmin) if vmax > vmin else np.zeros_like(vals)
        for b in range(nb):
            rows.append((args.species, b, (b + 0.5) / nb, feat,
                         vals[b], rel[b]))

    out = pd.DataFrame(rows, columns=["species", "bin", "x", "feature",
                                      "value", "relative"])
    fh = sys.stdout if args.out == "-" else open(args.out, "w")
    out.to_csv(fh, sep="\t", index=False)

if __name__ == "__main__":
    main()
