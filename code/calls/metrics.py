#!/usr/bin/env python3
"""Per-species metrics for Figs 2-3 from the v2 pericentromere calls.

data/supporting/pericentromere_fold.tsv
    each v2 pericentromere boundary placed on the folded TEL(0)->CEN(1) axis used by the
    tracks (arm split at the centromere midpoint of data/centromeres/<sp>.tsv), one row
    per chromosome arm.
data/pericentromere_species_metrics.tsv
    per species: median folded boundary (where the wall starts on the TEL->CEN axis),
    median pericentromere fraction and wall contrast (Cohen's d) of the v2 calls, and the
    satellite share of the centromere core = fraction of each chromosome's centromere
    interval (data/centromeres) covered by FasTAN tandem arrays >= 10 kb (data/tandem_arrays), median over
    chromosomes.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# pericentromere species -> data/profiles/ and data/centromeres/ name when the calls use the same assembly.
# Potato is the exception: the calls are on De_hap2 and have their own centromere file
# (data/centromeres/stuberosum_t2t.tsv), while data/profiles/stuberosum.tsv is on DM SolTub_3.0.
TRACK_NAME = {"zmays_t2t": "zmays"}


def read_cen(sp):
    f = ROOT / "data" / "centromeres" / f"{TRACK_NAME.get(sp, sp)}.tsv"
    if not f.exists():
        return None
    c = pd.read_csv(f, sep="\t", header=None, comment="#", dtype={0: str})
    c = c[pd.to_numeric(c[1], errors="coerce").notna()].iloc[:, :3]   # drop a header row
    c.columns = ["chromosome", "cen_start", "cen_end"]
    c = c.drop_duplicates("chromosome", keep="first")   # some files carry extra rows per chromosome
    return c.astype({"cen_start": float, "cen_end": float}).set_index("chromosome")


def core_sat_share(sp, cen):
    tan = ROOT / "data" / "tandem_arrays" / f"{sp}.bed.gz"   # FasTAN arrays >= 1 kb
    if not tan.exists():
        return np.nan
    t = pd.read_csv(tan, sep="\t", header=None, usecols=[0, 1, 2], dtype={0: str})
    t.columns = ["chrom", "s", "e"]
    t = t[t.e - t.s >= 10000]
    shares = []
    for ch, r in cen.iterrows():
        a = t[(t.chrom == ch) & (t.e > r.cen_start) & (t.s < r.cen_end)]
        cov = np.zeros(int(r.cen_end - r.cen_start), dtype=bool)
        for s, e in zip(a.s, a.e):
            cov[max(0, int(s - r.cen_start)):int(min(e, r.cen_end) - r.cen_start)] = True
        if len(cov):
            shares.append(cov.mean())
    return float(np.median(shares)) if shares else np.nan


calls = pd.read_csv(ROOT / "data" / "pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
v2 = calls[calls.version == "v2"]
fold, species = [], []
for sp, g in v2.groupby("species", sort=False):
    cen = read_cen(sp)
    if cen is None:          # holocentric Luzula: no single centromere to fold on
        species.append(dict(species=sp, mode=";".join(sorted(g["mode"].unique()))))
        continue
    n_skip = 0
    for _, r in g.iterrows():
        if r.chromosome not in cen.index or np.isnan(r.peri_start):
            continue
        mid = (cen.loc[r.chromosome, "cen_start"] + cen.loc[r.chromosome, "cen_end"]) / 2
        if not (r.peri_start <= mid <= r.peri_end):
            n_skip += 1   # call not around the folding centromere (e.g. anchored at a chromosome end)
            continue
        # left arm: TEL at 0 -> CEN at mid ; right arm: TEL at size -> CEN at mid
        for arm, x in (("L", r.peri_start / mid), ("R", (r["size"] - r.peri_end) / (r["size"] - mid))):
            fold.append(dict(species=sp, chromosome=r.chromosome, arm=arm,
                             x_peri=float(np.clip(x, 0, 1))))
    f = pd.DataFrame([x for x in fold if x["species"] == sp])
    if f.empty:
        f = pd.DataFrame(columns=["x_peri"])
    species.append(dict(
        species=sp, mode=";".join(sorted(g["mode"].unique())),
        n_chr_folded=int(len(f) / 2), n_chr_call_off_centromere=n_skip,
        x_peri_median=f.x_peri.median() if len(f) else np.nan,
        x_peri_q1=f.x_peri.quantile(0.25) if len(f) else np.nan,
        x_peri_q3=f.x_peri.quantile(0.75) if len(f) else np.nan,
        peri_frac_median=g.peri_frac.median(),
        contrast_median=g.contrast.median(),
        core_sat_share=core_sat_share(sp, cen),
    ))

pd.DataFrame(fold).to_csv(ROOT / "data" / "supporting" / "pericentromere_fold.tsv", sep="\t", index=False, float_format="%.4g")
m = pd.DataFrame(species)
m.to_csv(ROOT / "data" / "pericentromere_species_metrics.tsv", sep="\t", index=False, float_format="%.4g")
print(m.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
