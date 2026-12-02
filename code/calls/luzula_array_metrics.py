#!/usr/bin/env python3
"""Numbers behind Fig. 2e (Luzula sylvatica satellite-array meta-profile), so the text can
quote them from a table: data/supporting/luzula_array_metrics.tsv.

Arrays are called as in code/figures/fig2.R:panel_luz(): runs of adjacent 100-kb
windows with >= 50% FasTAN satellite coverage (data/supporting/luzula/satcov.bed).
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "data" / "supporting" / "luzula"


def rd(f, name):
    x = pd.read_csv(D / f, sep="\t", header=None, names=["chrom", "start", "end", name])
    return x


d = rd("satcov.bed", "sat")
for f, n in [("genecov.bed", "gene"), ("tecov.bed", "te"), ("CENH3.bed", "cenh3"), ("H3K9me2.bed", "h3k9me2")]:
    d = d.merge(rd(f, n), on=["chrom", "start", "end"], how="left")
d = d.sort_values(["chrom", "start"]).reset_index(drop=True)
d["isarr"] = d.sat >= 0.5
d["run"] = (d.isarr != d.isarr.shift()) | (d.chrom != d.chrom.shift())
d["run"] = d.run.cumsum()
arr = d[d.isarr].groupby("run").agg(chrom=("chrom", "first"), s=("start", "min"), e=("end", "max"))
arr["half_Mb"] = (arr.e - arr.s) / 2 / 1e6

# windows inside arrays vs windows >= 300 kb from any array edge
inside = d[d.isarr]
far = []
for ch, g in d.groupby("chrom"):
    a = arr[arr.chrom == ch]
    mid = (g.start + g.end) / 2
    dist = np.min([np.maximum(0, np.maximum(a.s.values[i] - mid, mid - a.e.values[i])) for i in range(len(a))], axis=0) \
        if len(a) else np.full(len(g), np.inf)
    far.append(g[dist >= 3e5])
far = pd.concat(far)

rows = [
    ("n_arrays", len(arr)),
    ("array_half_width_Mb_mean", arr.half_Mb.mean()),
    ("array_half_width_Mb_median", arr.half_Mb.median()),
    ("array_windows", int(d.isarr.sum())),
    ("genome_windows", len(d)),
]
for f in ["gene", "te", "cenh3", "h3k9me2"]:
    rows += [(f"{f}_mean_in_arrays", inside[f].mean()), (f"{f}_mean_ge300kb_from_arrays", far[f].mean())]
q = d.cenh3.quantile(0.98)
rows.append(("satcov_mean_in_top2pct_cenh3_windows", d[d.cenh3 >= q].sat.mean()))
out = pd.DataFrame(rows, columns=["metric", "value"])
out.to_csv(ROOT / "data" / "supporting" / "luzula_array_metrics.tsv", sep="\t", index=False, float_format="%.4g")
print(out.to_string(index=False))
