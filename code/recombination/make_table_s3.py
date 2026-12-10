#!/usr/bin/env python3
"""Table S3: crossover and genetic-map datasets used to test the pericentromere calls, with the per-genome results
(config/recomb_sources.tsv + results/recombination/summary.tsv from scripts/recomb_summary.py and the per-chromosome
results/recombination/<sp>/compare_chrom.tsv of scripts/recomb_profile.py).
  out: manuscript/tables/Table_S3.tsv
"""
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
src = pd.read_csv(R / "config/recomb_sources.tsv", sep="\t")
s = pd.read_csv(R / "results/recombination/summary.tsv", sep="\t")
cold = {}
for g in s.genome:
    t = pd.read_csv(R / "results/recombination" / g / "compare_chrom.tsv", sep="\t")
    cold[g] = round((t.lrr_mb / t.call_mb).median(), 2) if g in set(s.genome[s.x_co_median.notna()]) else np.nan
t = src.merge(s[["genome", "species", "crossovers", "chromosomes", "call_share_len", "call_share_co", "in_out_pooled",
                 "contrast_d", "x_peri_median", "x_co_median"]], on="genome", how="inner")
t["cold_over_call_median"] = t.genome.map(cold)
t = t[["species", "genome", "data", "source", "original_assembly", "unit", "crossovers", "chromosomes",
       "call_share_len", "call_share_co", "in_out_pooled", "contrast_d", "x_peri_median", "x_co_median",
       "cold_over_call_median"]].sort_values("in_out_pooled")
# for genetic maps and rate maps the count is an equivalent: summed cM / 100 x meioses, or the summed rate
t = t.rename(columns={"crossovers": "crossovers_or_equivalent"})
t.to_csv(R / "manuscript/tables/Table_S3.tsv", sep="\t", index=False)
print(t.drop(columns=["data", "source"]).to_string(index=False))
