#!/usr/bin/env python3
"""Crossover landscape of a genome against its pericentromere calls (Robin, via Jacob, 2026-12-10: are the calls
the crossover-suppressed pericentromere, or only the heterochromatin flanking the centromere?).

Input: results/recombination/<SP>/events.tsv, crossovers already on our assembly (tab-separated, header):
  chrom, start, end      1-based closed interval holding the crossover (start = end for a point)
  [weight]               default 1 (e.g. 0.5 for a crossover seen in one of two reciprocal products)
and an optional first line "# meioses=N" (number of meioses sampled); with it the density is also in cM/Mb.
Each crossover's weight is spread over the windows its interval overlaps, in proportion to the overlap.
A genetic map enters as the intervals between consecutive markers (in physical order, out-of-order markers dropped)
with weight = delta cM / 100 and "# meioses=1", which gives cM/Mb. Instead of events.tsv, a rate map already on our
assembly can be given as rate.bed (chrom, start, end, rate; 0-based), e.g. an LD-based rho map: it is averaged into
the windows by overlap.

Windows: scratch/<SP>/windows.bed (the profile windows); centromeres: config/centromeres/<SP>.tsv; calls: v2 rows
of data/pericentromere_calls.tsv for SPECIES (default SP; potato: stuberosum_t2t).

  usage: scripts/recomb_profile.py SP [--species CALLS_SP] [--smooth 5] [--frac 0.25]
  out (results/recombination/<SP>/):
    co_windows.bed      chrom, start, end, crossovers per Mb (or cM/Mb with meioses)
    co_profile.tsv      folded TEL(0)->CEN(1) by scripts/metaprofile.py (feature "crossover"), 100 bins
    co_fold.tsv         per arm: the folded call boundary (x_peri, as data/pericentromere_fold.tsv) and the folded
                        LRR boundary (x_co), TEL = 0, CEN = 1; only chromosomes whose call contains the centromere
    span.bed (input)    optional, marker datasets (scripts/recomb_spans.py): windows outside the first-last marker span of
                        each chromosome, and chromosomes without markers, are left out (density missing, not zero)
    compare_chrom.tsv   per chromosome: crossovers; share inside the v2 call vs the call's share of the chromosome
                        (both within the span: span_mb, call_span_mb);
                        density inside / outside the call; the low-recombination region (LRR) around the centromere
                        = run of windows, outward from the centromere, whose smoothed density (SMOOTH windows) stays
                        below FRAC x the chromosome mean (SMOOTH: see --smooth); its Jaccard with the call and the distance between their
                        edges (left and right, Mb; positive = LRR wider than the call)
"""
import argparse, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("sp"); ap.add_argument("--species"); ap.add_argument("--smooth", type=int, default=0,
                help="windows to smooth over; 0 (default) = auto: at least 5, and enough to hold ~20 crossovers at the\n                chromosome mean (sparse data, e.g. tomato pollen), at most a quarter of the chromosome; rate maps: 5")
ap.add_argument("--frac", type=float, default=0.25)
a = ap.parse_args()
SP, CS = a.sp, a.species or a.sp
CEN = {"zmays_t2t": "zmays"}.get(SP, SP)   # maize: the Mo17 centromeres are filed under the profile name
O = R / "results/recombination" / SP
D = R / "scratch" / SP
RATE = not (O / "events.tsv").exists() and (O / "rate.bed").exists()
first = "" if RATE else open(O / "events.tsv").readline()
meioses = int(first.split("=")[1]) if first.startswith("# meioses=") else None
w = pd.read_csv(D / "windows.bed", sep="\t", header=None, names=["chrom", "start", "end"], dtype={"chrom": str})
w["co"] = 0.0
if RATE:   # a rate map already on our assembly (e.g. LD-based rho, cM/Mb): overlap-weighted mean per window
    rt = pd.read_csv(O / "rate.bed", sep="\t", header=None, names=["chrom", "start", "end", "v"], dtype={"chrom": str},
                     comment="#")
    for c, g in rt.groupby("chrom"):
        wi = w.index[w.chrom == c]
        ws, we = w.loc[wi, "start"].to_numpy(), w.loc[wi, "end"].to_numpy()
        num = np.zeros(len(wi)); den = np.zeros(len(wi))
        for s, e, v in zip(g.start.to_numpy(), g.end.to_numpy(), g.v.to_numpy()):
            ov = np.clip(np.minimum(we, e) - np.maximum(ws, s), 0, None); num += ov * v; den += ov
        w.loc[wi, "co"] = np.where(den > 0, num / np.maximum(den, 1), np.nan) * (we - ws) / 1e6
    ev = pd.DataFrame({"weight": [np.nan]})
else:
    ev = pd.read_csv(O / "events.tsv", sep="\t", comment="#", dtype={"chrom": str})
    if "weight" not in ev:
        ev["weight"] = 1.0
for c, g in ([] if RATE else ev.groupby("chrom")):
    wi = w.index[w.chrom == c]
    if len(wi) == 0:
        print(f"[{SP}] {len(g)} crossovers on {c}, which has no windows", file=sys.stderr); continue
    ws, we = w.loc[wi, "start"].to_numpy(), w.loc[wi, "end"].to_numpy()   # 0-based half-open
    acc = np.zeros(len(wi))
    for s, e, wt in zip(g.start.to_numpy() - 1, g.end.to_numpy(), g.weight.to_numpy()):
        ov = np.clip(np.minimum(we, e) - np.maximum(ws, s), 0, None)
        if e - s <= 1 or ov.sum() == 0:
            k = np.searchsorted(ws, s, side="right") - 1
            if 0 <= k < len(acc): acc[k] += wt
        else:
            acc += wt * ov / ov.sum()
    w.loc[wi, "co"] = acc
w["mb"] = (w.end - w.start) / 1e6
w["dens"] = w.co / w.mb if meioses is None else w.co / meioses * 100 / w.mb
# marker datasets: crossovers are only visible between the first and last marker of a chromosome
# (results/recombination/<SP>/span.bed, scripts/recomb_spans.py); outside it, and on chromosomes without markers,
# density is missing, not zero (Jacob, 2026-12-10: "the p.patens profile is a bit different right")
SPAN = None
if (O / "span.bed").exists():
    SPAN = pd.read_csv(O / "span.bed", sep="\t", header=None, names=["chrom", "s", "e", "n"],
                       dtype={"chrom": str}).set_index("chrom")
    wm = (w.start + w.end) / 2
    ok = w.chrom.map(SPAN.s).lt(wm) & w.chrom.map(SPAN.e).gt(wm)
    w.loc[~ok.fillna(False).astype(bool), "dens"] = np.nan
unit = "rate map units" if RATE else ("crossovers per Mb" if meioses is None else "cM/Mb")
w[["chrom", "start", "end"]].assign(v=w.dens.round(6)).to_csv(O / "co_windows.bed", sep="\t", header=False, index=False)
subprocess.run(["/home/jg2070/miniforge3/bin/python3", str(R / "scripts/metaprofile.py"), "--dir", str(O),
                "--sizes", str(D / "chrom.sizes"), "--cen", str(R / "config/centromeres" / f"{CEN}.tsv"),
                "--species", SP, "--nbins", "100", "--tracks", "crossover:co_windows.bed",
                "--out", str(O / "co_profile.tsv")], check=True, stdout=subprocess.DEVNULL)

cen = pd.read_csv(R / "config/centromeres" / f"{CEN}.tsv", sep="\t", dtype={"chrom": str}).set_index("chrom")
calls = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
calls = calls[(calls.species == CS) & (calls.version == "v2")].set_index("chromosome")
rows, fold = [], []
for c, g in w.groupby("chrom", sort=False):
    if c not in calls.index:
        continue
    if SPAN is not None and c not in SPAN.index:
        continue                      # no markers on this chromosome: nothing to compare
    k = calls.loc[c]; L = k["size"]; ps, pe = k.peri_start, k.peri_end
    g = g[g.dens.notna()]             # windows where crossovers can be seen (all, except outside a marker span)
    if g.empty:
        continue
    mid = (g.start + g.end) / 2
    inside = (mid >= ps) & (mid <= pe)
    tot = g.co.sum()
    span_mb, call_span_mb = g.mb.sum(), g.mb[inside].sum()
    r = dict(chrom=c, size_mb=round(L / 1e6, 2), crossovers=round(tot, 1), call_mb=round((pe - ps) / 1e6, 2),
             span_mb=round(span_mb, 2), call_span_mb=round(call_span_mb, 2),
             call_share_len=round(call_span_mb / span_mb, 3),
             call_share_co=round(g.co[inside].sum() / tot, 3) if tot else np.nan,
             dens_in=round(g.dens[inside].mean(), 3), dens_out=round(g.dens[~inside].mean(), 3))
    r["in_out_ratio"] = round(r["dens_in"] / r["dens_out"], 3) if r["dens_out"] else np.nan
    cm_ = (cen.loc[c].cen_start + cen.loc[c].cen_end) / 2 if c in cen.index else np.nan
    if c in cen.index and tot > 0 and g.start.min() <= cm_ <= g.end.max():   # centromere within the visible span
        cm = (cen.loc[c].cen_start + cen.loc[c].cen_end) / 2
        k = a.smooth or (5 if RATE else int(np.clip(np.ceil(20 / max(tot / len(g), 1e-9)), 5, max(5, len(g) // 4))))
        sm = g.dens.rolling(k, center=True, min_periods=1).mean().to_numpy()
        thr = a.frac * g.dens.mean()
        gi = g.reset_index(drop=True)
        k0 = int(np.argmin(np.abs(((gi.start + gi.end) / 2).to_numpy() - cm)))
        lo = k0
        while lo > 0 and sm[lo - 1] < thr: lo -= 1
        hi = k0
        while hi < len(gi) - 1 and sm[hi + 1] < thr: hi += 1
        ls_, le_ = gi.start[lo], gi.end[hi]
        inter = max(0, min(le_, pe) - max(ls_, ps)); union = max(le_, pe) - min(ls_, ps)
        r.update(lrr_start_mb=round(ls_ / 1e6, 2), lrr_end_mb=round(le_ / 1e6, 2), lrr_mb=round((le_ - ls_) / 1e6, 2),
                 call_start_mb=round(ps / 1e6, 2), call_end_mb=round(pe / 1e6, 2),
                 jaccard_lrr_call=round(inter / union, 3),
                 left_edge_diff_mb=round((ps - ls_) / 1e6, 2), right_edge_diff_mb=round((le_ - pe) / 1e6, 2),
                 smooth_windows=k)
        # folded TEL(0)->CEN(1) boundaries per arm, as scripts/pericen_metrics.py folds the call (only where the call
        # contains the centromere midpoint, as there)
        if ps <= cm <= pe:
            for arm, xp, xc in (("L", ps / cm, ls_ / cm), ("R", (L - pe) / (L - cm), (L - le_) / (L - cm))):
                fold.append(dict(chrom=c, arm=arm, x_peri=round(float(np.clip(xp, 0, 1)), 4),
                                 x_co=round(float(np.clip(xc, 0, 1)), 4)))
    rows.append(r)
t = pd.DataFrame(rows)
t.to_csv(O / "compare_chrom.tsv", sep="\t", index=False)
pd.DataFrame(fold, columns=["chrom", "arm", "x_peri", "x_co"]).to_csv(O / "co_fold.tsv", sep="\t", index=False)
print(f"[{SP}] {ev.weight.sum():.0f} crossovers ({unit}{'' if meioses is None else f', {meioses} meioses'}); "
      f"{len(t)} chromosomes with calls")
cols = ["call_share_len", "call_share_co", "in_out_ratio"] + (["lrr_mb", "call_mb", "jaccard_lrr_call"] if "lrr_mb" in t else [])
print("median:", t[cols].median().round(3).to_dict())
