#!/usr/bin/env python3
"""Call a centromere interval per chromosome from a 'centromeric signal' track.

For satellite species the signal is the centromeric tandem-satellite coverage;
for TE-based species it can be a specific centromeric-repeat-family coverage.
This is deliberately INDEPENDENT of the generic all-repeat 'TE' track used for
display, so it does not pre-bake the gene/TE gradient.

The centromere is the dominant contiguous peak of the signal: we smooth the
per-window signal, take the global max window per chromosome, and expand left
and right while the signal stays above frac*max.

Input : BED3+value (chrom,start,end,signal)
Output: tsv  chrom <tab> cen_start <tab> cen_end  (to stdout)
"""
import argparse, sys
import numpy as np
import pandas as pd

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--signal", required=True)
    ap.add_argument("--frac", type=float, default=0.25,
                    help="expand peak while signal > frac*peakmax")
    ap.add_argument("--smooth", type=int, default=3, help="rolling window (bins)")
    ap.add_argument("--minsignal", type=float, default=0.0,
                    help="ignore chroms whose peak < this (no real array)")
    args = ap.parse_args()

    df = pd.read_csv(args.signal, sep="\t", header=None,
                     names=["chrom", "start", "end", "v"], dtype={"chrom": str})
    df["v"] = pd.to_numeric(df["v"], errors="coerce").fillna(0.0)

    print("chrom\tcen_start\tcen_end")
    for chrom, g in df.groupby("chrom", sort=False):
        g = g.sort_values("start").reset_index(drop=True)
        s = g["v"].rolling(args.smooth, center=True, min_periods=1).mean().values
        peak = np.nanmax(s)
        if peak <= args.minsignal or peak == 0:
            continue
        i = int(np.nanargmax(s))
        thr = args.frac * peak
        lo = i
        while lo > 0 and s[lo - 1] >= thr:
            lo -= 1
        hi = i
        while hi < len(s) - 1 and s[hi + 1] >= thr:
            hi += 1
        cen_start = int(g["start"].iloc[lo])
        cen_end = int(g["end"].iloc[hi])
        print(f"{chrom}\t{cen_start}\t{cen_end}")

if __name__ == "__main__":
    main()
