#!/usr/bin/env python3
"""Collect the pericentromere mapper outputs (results/pericen/<sp>/{v2,v1}[_te]/)
into two tables:

  data/pericentromere_calls.tsv    one row per species x version x chromosome
  data/supporting/pericentromere_summary.tsv  one row per species: medians of the v2 calls,
                                   plus v1/v2 agreement (Jaccard of the intervals)

Mode per chromosome follows code/calls/species.tsv; for 'sat+te' species
(Rosa canina) a chromosome takes its satellite-mode call when it has centromeric
arrays, otherwise its TE-mode call.
"""
import csv
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "pericen"
cfg = pd.read_csv(ROOT / "code" / "calls" / "species.tsv", sep="\t")


def load(sp, run):
    f = RES / sp / run / f"{sp}.fa_genome_metadata.csv"
    return pd.read_csv(f) if f.exists() else None


rows = []
for _, c in cfg.iterrows():
    sp, mode = c["sp"], c["mode"]
    for v in ("v2", "v1"):
        d = load(sp, v)
        if d is None:
            continue
        d = d.assign(mode="te" if mode == "te" else ("holo" if mode == "holo" else "sat"))
        if mode == "sat+te":
            t = load(sp, v + "_te")
            if t is not None:
                t = t.set_index("chromosome.name")
                no_sat = d["centromere_end"] <= 0
                for col in ("centromere_start", "centromere_end", "pericentromere_start",
                            "pericentromere_end", "pericentromere_contrast"):
                    if col in t:
                        d.loc[no_sat, col] = d.loc[no_sat, "chromosome.name"].map(t[col]).values
                d.loc[no_sat, "mode"] = "te"
        for _, r in d.iterrows():
            # holocentric output: ';'-separated interval lists; monocentric: one interval
            starts = [float(x) for x in str(r["pericentromere_start"]).split(";") if x not in ("", "nan")]
            ends = [float(x) for x in str(r["pericentromere_end"]).split(";") if x not in ("", "nan")]
            iv = sorted((s, e) for s, e in zip(starts, ends) if e > s)
            ok = len(iv) > 0
            ps, pe = (iv[0][0], max(e for _, e in iv)) if ok else (np.nan, np.nan)
            bp, cur_s, cur_e = 0.0, None, None          # merged bp covered by the intervals
            for s, e in iv:
                if cur_e is None or s > cur_e:
                    bp += (cur_e - cur_s) if cur_e is not None else 0
                    cur_s, cur_e = s, e
                else:
                    cur_e = max(cur_e, e)
            bp += (cur_e - cur_s) if cur_e is not None else 0
            rows.append(dict(
                species=sp, version=v, mode=r["mode"], chromosome=r["chromosome.name"],
                size=int(r["size"]),
                cen_start=int(r["centromere_start"]), cen_end=int(r["centromere_end"]),
                peri_start=int(ps) if ok else np.nan, peri_end=int(pe) if ok else np.nan,
                n_peri_intervals=len(iv),
                peri_frac=bp / r["size"] if ok else np.nan,
                contrast=r.get("pericentromere_contrast", np.nan),
                cen_arrays_starts=r.get("centromere_arrays_starts", ""),
                cen_arrays_ends=r.get("centromere_arrays_ends", ""),
            ))

calls = pd.DataFrame(rows)
calls.to_csv(ROOT / "data" / "pericentromere_calls.tsv", sep="\t", index=False,
             quoting=csv.QUOTE_MINIMAL)


def jaccard(a, b):
    if np.isnan(a.peri_start) or np.isnan(b.peri_start):
        return np.nan
    inter = max(0, min(a.peri_end, b.peri_end) - max(a.peri_start, b.peri_start))
    union = max(a.peri_end, b.peri_end) - min(a.peri_start, b.peri_start)
    return inter / union if union > 0 else np.nan


summ = []
for sp, g in calls.groupby("species", sort=False):
    v2 = g[g.version == "v2"].set_index("chromosome")
    v1 = g[g.version == "v1"].set_index("chromosome")
    jac = [jaccard(v2.loc[ch], v1.loc[ch]) for ch in v2.index if ch in v1.index]
    has_cen = v2.cen_end > 0
    summ.append(dict(
        species=sp,
        mode=";".join(sorted(v2["mode"].unique())),
        n_chr=len(v2),
        n_called=int(v2.peri_frac.notna().sum()),
        peri_frac_median=v2.peri_frac.median(),
        peri_frac_q1=v2.peri_frac.quantile(0.25),
        peri_frac_q3=v2.peri_frac.quantile(0.75),
        peri_Mb_median=((v2.peri_end - v2.peri_start) / 1e6).median(),
        cen_Mb_median=((v2.cen_end - v2.cen_start)[has_cen] / 1e6).median() if has_cen.any() else np.nan,
        contrast_median=v2.contrast.median(),
        peri_frac_v1_median=v1.peri_frac.median() if len(v1) else np.nan,
        v1_v2_jaccard_median=np.nanmedian(jac) if jac else np.nan,
    ))
summ = pd.DataFrame(summ)
summ.to_csv(ROOT / "data" / "supporting" / "pericentromere_summary.tsv", sep="\t", index=False, float_format="%.4g")
print(summ.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
