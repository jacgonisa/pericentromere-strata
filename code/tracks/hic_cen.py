#!/usr/bin/env python3
"""Test centromere intervals with inter-chromosomal Hi-C contacts. Centromeres cluster in interphase, so if a set of
intervals is right, the contacts each chromosome makes with the OTHER chromosomes' intervals peak at its own
interval (leave-one-out virtual 4C; the chromosome's own interval is never part of its bait). Reads the mcool of
scripts/pericen_hic_cen.sh.

  usage: scripts/pericen_hic_cen.py SP RUN RES CEN_FILE [CEN_FILE ...]
  e.g.   scripts/pericen_hic_cen.py mpolymorpha SRR13728992 50000 config/centromeres/mpolymorpha{,_centrominer}.tsv
  out:   results/pericen_hic/<SP>/<RUN>_v4c_<res>.tsv   per bin and centromere file: mean over the partner
                                                       chromosomes of (balanced contacts with the partner's interval
                                                       +-100 kb) / (that partner's mean over all bins of the chromosome),
                                                       smoothed over 5 bins
         results/pericen_hic/<SP>/<RUN>_v4c_<res>_summary.tsv  per chromosome and file: interior peak (1 Mb at
                                                       each end excluded, where telomere clustering dominates), its
                                                       distance to the file's midpoint, mean signal over the file's
                                                       interval and the share of interior bins above it
Bins without a balancing weight (low coverage, e.g. long satellite arrays) are NA and skipped.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import cooler

R = Path(__file__).resolve().parents[1]
SP, RUN, RES = sys.argv[1], sys.argv[2], int(sys.argv[3]); files = sys.argv[4:]
c = cooler.Cooler(str(R / f"scratch/{SP}/hic_{RUN}/{RUN}.mcool") + f"::/resolutions/{RES}")
ch = c.chromnames; END = int(1e6 // RES)
OUT = R / f"results/pericen_hic/{SP}"; OUT.mkdir(parents=True, exist_ok=True)
blk = {(a, b): c.matrix(balance=True).fetch(a, b) for a in ch for b in ch if a != b}
prof, summ = [], []
for f in files:
    tag = Path(f).stem
    t = pd.read_csv(R / f, sep="\t", dtype={"chrom": str}).set_index("chrom")
    for a in ch:
        if a not in t.index: continue
        ps = []
        for b in ch:
            if b == a or b not in t.index: continue
            s, e = int((t.loc[b].cen_start - 1e5) // RES), int((t.loc[b].cen_end + 1e5) // RES) + 1
            x = np.nanmean(blk[(a, b)][:, max(s, 0):e], axis=1); ps.append(x / np.nanmean(x))
        p = pd.Series(np.nanmean(ps, axis=0)).rolling(5, center=True, min_periods=2).mean().values
        q = p.copy(); q[:END] = np.nan; q[-END:] = np.nan
        mid = (t.loc[a].cen_start + t.loc[a].cen_end) / 2; top = np.nanargmax(q) * RES + RES / 2
        own = np.nanmean(p[int(t.loc[a].cen_start // RES):int(t.loc[a].cen_end // RES) + 1])
        summ.append(dict(file=tag, chrom=a, peak_mb=round(top / 1e6, 2), mid_mb=round(mid / 1e6, 2),
                         dist_mb=round(abs(top - mid) / 1e6, 2), own_signal=round(own, 2),
                         share_bins_above=round(float((q > own).sum() / np.isfinite(q).sum()), 4)))
        L = c.chromsizes[a]
        prof += [dict(file=tag, chrom=a, start=k * RES, end=min((k + 1) * RES, L), v4c=v) for k, v in enumerate(p)]
pd.DataFrame(prof).to_csv(OUT / f"{RUN}_v4c_{RES // 1000}kb.tsv", sep="\t", index=False, na_rep="NA", float_format="%.4f")
s = pd.DataFrame(summ); s.to_csv(OUT / f"{RUN}_v4c_{RES // 1000}kb_summary.tsv", sep="\t", index=False)
print(s.to_string(index=False))
