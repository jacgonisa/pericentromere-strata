#!/usr/bin/env python3
"""Summary of the recombination check across genomes (results/recombination/<sp>/, scripts/recomb_profile.py).

  usage: scripts/recomb_summary.py
  out:   results/recombination/summary.tsv   one row per genome: data source, crossovers, chromosomes, call share of
                                             length and of crossovers (pooled), pooled density inside / outside the
                                             call, medians of the per-chromosome ratio and of LRR/call Jaccard, and the
                                             call's contrast d and breadth (data/pericentromere_species_metrics.tsv)
         figures/explore/recomb_vs_calls.png  left: TEL->CEN profiles (crossover density, gene and TE cover, each
                                             scaled to its maximum) with the folded v2 call shaded from the species'
                                             median boundary; right: pooled inside/outside crossover density vs d
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = Path(__file__).resolve().parents[1]
O = R / "results/recombination"
SRC = {  # genome: (label, data)
    "athaliana": ("A. thaliana", "Col x Ler F2 crossovers (Lian 2022), TAIR10 -> Col-CEN"),
    "slycopersicum": ("S. lycopersicum", "pollen crossovers, 5 hybrids (Fuentes 2024), SL4.0 -> SL3.0"),
    "osativa": ("O. sativa", "rice NAM RIL crossovers (Chen 2026), IRGSP-1.0 -> T2T-NIP"),
    "taestivum": ("T. aestivum", "Chinese Spring x Renan RILs (Kitt 2021), RefSeq v1.0 -> CS-IAAS"),
    "zmays_t2t": ("Z. mays", "IBM Syn10 DH (B73 x Mo17; Liu 2015), B73 v2 -> Mo17"),
    "stuberosum_t2t": ("S. tuberosum", "DM x M6 F2 (Endelman & Jansky 2016), DM v4 -> Desiree hap2"),
    "brapa": ("B. rapa", "R500 x IMB211 RILs (Markelz 2017), Chiifu v1.5 -> Mizuna"),
    "bdistachyon": ("B. distachyon", "Bd21 x Bd1-1 RILs (Woods 2017), Bd21 v2 -> T2T"),
    "creinhardtii": ("C. reinhardtii", "tetrads (Liu 2018), v5.5 -> v6"),
    "ppatens": ("P. patens", "188 haploid lines, 194 markers (Kamisugi 2008)"),
    "mpolymorpha": ("M. polymorpha", "LD-based rate, 104 accessions (Beaulieu 2025), v6.1 -> v7.1"),
    "zjujuba": ("Z. jujuba", "JMS2 x Jiaocheng 5 F1, crossovers re-called from reads (Yan 2022), no lift"),
    "alyrata": ("A. lyrata", "Karhumäki x Mayodan F2, 2 families, ddRAD (Hämälä 2017), v1.0 -> MN47 long-read"),
}
TRACK = {"zmays_t2t": "zmays", "stuberosum_t2t": "stuberosum"}
# genomes whose data are dense enough to place the low-recombination boundary per chromosome; the others (sparse
# tetrads, marker maps with gaps in the calls, an LD-based rate around calls that miss the centromere) give the
# crossover line and the inside/outside contrast only
BOUNDARY = {"athaliana", "slycopersicum", "osativa", "taestivum", "zmays_t2t", "stuberosum_t2t", "bdistachyon",
            "zjujuba", "alyrata"}
met = pd.read_csv(R / "data/pericentromere_species_metrics.tsv", sep="\t").set_index("species")
rows = []
for sp, (lab, src) in SRC.items():
    f = O / sp / "compare_chrom.tsv"
    if not f.exists():
        continue
    t = pd.read_csv(f, sep="\t")
    co_in = (t.crossovers * t.call_share_co).sum(); co_all = t.crossovers.sum()
    len_in, len_all = (t.call_span_mb.sum(), t.span_mb.sum()) if "span_mb" in t else (t.call_mb.sum(), t.size_mb.sum())
    pooled = (co_in / len_in) / ((co_all - co_in) / (len_all - len_in)) if co_all > co_in else np.nan
    cf = O / sp / "co_fold.tsv"
    xco = pd.read_csv(cf, sep="\t").x_co.median() if (sp in BOUNDARY and cf.exists()) else np.nan
    rows.append(dict(genome=sp, species=lab, data=src, crossovers=round(co_all, 1), chromosomes=len(t),
                     call_share_len=round(len_in / len_all, 3), call_share_co=round(co_in / co_all, 3),
                     in_out_pooled=round(pooled, 3), in_out_median=round(t.in_out_ratio.median(), 3),
                     jaccard_lrr_call_median=round(t.jaccard_lrr_call.median(), 3) if "jaccard_lrr_call" in t else np.nan,
                     contrast_d=met.loc[sp, "contrast_median"], breadth=met.loc[sp, "peri_frac_median"],
                     x_peri_median=met.loc[sp, "x_peri_median"], x_co_median=round(xco, 4)))
s = pd.DataFrame(rows).sort_values("in_out_pooled")
s.to_csv(O / "summary.tsv", sep="\t", index=False)
print(s.drop(columns="data").to_string(index=False))

n = len(s)
fig = plt.figure(figsize=(12, 1.25 * n + 1))
gs = fig.add_gridspec(n, 2, width_ratios=[1.3, 1], wspace=0.35, hspace=0.25)
for i, r in enumerate(s.itertuples()):
    ax = fig.add_subplot(gs[i, 0])
    co = pd.read_csv(O / r.genome / "co_profile.tsv", sep="\t")
    tr = pd.read_csv(R / "tracks" / f"{TRACK.get(r.genome, r.genome)}.tsv", sep="\t")
    if not np.isnan(r.x_peri_median):
        ax.axvspan(r.x_peri_median, 1, color="0.85", lw=0)
    if not np.isnan(r.x_co_median):
        ax.axvspan(r.x_co_median, 1, color="#7B3294", alpha=0.18, lw=0)
    for feat, col, d in [("gene", "#1b9e77", tr), ("TE", "#377eb8", tr), ("crossover", "k", co)]:
        g = d[d.feature == feat].sort_values("x")
        if len(g) and g.value.max() > 0:
            ax.plot(g.x, g.value / g.value.max(), color=col, lw=1.6 if feat == "crossover" else 1)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.05); ax.set_yticks([])
    ax.text(0.01, 0.92, f"{r.species}  (d = {r.contrast_d:.1f})", transform=ax.transAxes, fontsize=8, style="italic",
            va="top")
    ax.set_xticks([0, 1] if i == n - 1 else []); ax.set_xticklabels(["TEL", "CEN"] if i == n - 1 else [])
    if i == 0:
        ax.set_title("crossovers (black), genes (green), TE (blue); grey = v2 call, purple = crossover-cold", fontsize=8)
ax = fig.add_subplot(gs[:, 1])
ax.scatter(s.contrast_d, s.in_out_pooled, c="k", s=18)
for r in s.itertuples():
    ax.annotate(r.species, (r.contrast_d, r.in_out_pooled), fontsize=7, style="italic", xytext=(3, 2),
                textcoords="offset points")
ax.set_yscale("log"); ax.axhline(1, color="0.6", lw=0.8, ls="--")
ax.set_xlabel("wall contrast of the call (Cohen's d)"); ax.set_ylabel("crossover density inside / outside the call")
rho = s[["contrast_d", "in_out_pooled"]].corr(method="spearman").iloc[0, 1]
ax.set_title(f"Spearman rho = {rho:.2f} (n = {n})", fontsize=8)
fig.savefig(R / "figures/explore/recomb_vs_calls.png", dpi=200, bbox_inches="tight")
print(f"Spearman d vs in/out: {rho:.2f}")
