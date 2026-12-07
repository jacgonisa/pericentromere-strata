#!/usr/bin/env python3
"""Call one CENH3 domain per chromosome from binned ChIP and input counts (scripts/pericen_cenh3_map.sh).

Per bin: enrichment = log2((chip + 1) / C) - log2((input + 1) / I), C and I the genome-wide totals, smoothed by a
centred 5-bin mean. The call is the smoothed maximum, extended both ways while the smoothed enrichment stays at or
above half the peak value (log2 >= peak - 1), across gaps of up to GAP bins. Reported per chromosome:
  peak_log2      smoothed enrichment at the peak
  share          fraction of the chromosome's excess ChIP (sum of max(chip/C - input/I, 0)) inside the call
  second_log2    best smoothed enrichment > 2 Mb from the call (a second candidate; close to peak = ambiguous)
  q10_peak_mb    peak position using MAPQ >= 10 reads only (should fall inside the call when it is not satellite)
  old_*          the coordinates in --old, and whether they overlap the call
A chromosome is 'clear' when peak_log2 >= 1, share >= 0.3 and peak_log2 - second_log2 >= 1.
"""
import argparse
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("bins"); ap.add_argument("out")
ap.add_argument("--old"); ap.add_argument("--min-chrom", type=float, default=1e6)
ap.add_argument("--smooth", type=int, default=5); ap.add_argument("--gap", type=int, default=5)
a = ap.parse_args()

b = pd.read_csv(a.bins, sep="\t", dtype={"chrom": str})
old = pd.read_csv(a.old, sep="\t", dtype={"chrom": str}).set_index("chrom") if a.old else None


def smooth(x, k):
    return pd.Series(x).rolling(k, center=True, min_periods=1).mean().to_numpy()


def call(df, chip, inp):
    C, I = b[chip].sum(), b[inp].sum()
    e = np.log2((df[chip].to_numpy() + 1) / C) - np.log2((df[inp].to_numpy() + 1) / I)
    s = smooth(e, a.smooth)
    p = int(np.nanargmax(s)); thr = s[p] - 1
    lo = hi = p; gap = 0; i = p
    while i + 1 < len(s):
        i += 1
        if s[i] >= thr: hi = i; gap = 0
        else:
            gap += 1
            if gap > a.gap: break
    gap = 0; i = p
    while i - 1 >= 0:
        i -= 1
        if s[i] >= thr: lo = i; gap = 0
        else:
            gap += 1
            if gap > a.gap: break
    excess = np.clip(df[chip].to_numpy() / C - df[inp].to_numpy() / I, 0, None)
    share = excess[lo:hi + 1].sum() / excess.sum() if excess.sum() > 0 else np.nan
    st, en = df.start.to_numpy(), df.end.to_numpy()
    far = (en < st[lo] - 2e6) | (st > en[hi] + 2e6)
    second = s[far].max() if far.any() else np.nan
    return p, lo, hi, s[p], share, second


rows = []
for chrom, df in b.groupby("chrom", sort=False):
    if df.end.max() < a.min_chrom:
        continue
    df = df.reset_index(drop=True)
    p, lo, hi, pk, share, second = call(df, "chip", "input")
    q = call(df, "chip_q10", "input_q10")
    r = dict(chrom=chrom, chrom_mb=round(df.end.max() / 1e6, 2),
             cen_start=int(df.start[lo]), cen_end=int(df.end[hi]), width_kb=int((df.end[hi] - df.start[lo]) / 1e3),
             peak_mb=round((df.start[p] + 5e3) / 1e6, 2), peak_log2=round(pk, 2), share=round(share, 2),
             second_log2=round(second, 2), q10_peak_mb=round((df.start[q[0]] + 5e3) / 1e6, 2),
             q10_in_call=bool(df.start[lo] <= df.start[q[0]] <= df.end[hi]))
    r["clear"] = bool(pk >= 1 and share >= 0.3 and (np.isnan(second) or pk - second >= 1))
    if old is not None and chrom in old.index:
        o = old.loc[chrom]
        r.update(old_start=int(o.cen_start), old_end=int(o.cen_end),
                 old_overlaps=bool(o.cen_start < df.end[hi] and o.cen_end > df.start[lo]))
    rows.append(r)
res = pd.DataFrame(rows)
res.to_csv(a.out, sep="\t", index=False)
print(res.to_string(index=False))
