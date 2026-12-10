#!/usr/bin/env python3
"""Tomato crossovers on SL3.0 Heinz 1706 (scratch/slycopersicum/genome.fa, chromosomes 1..12) for the recombination
check of the pericentromere calls (Robin, via Jacob, 2026-12-10; brief scratch/recomb/BRIEF.md).

events.tsv (used by scripts/recomb_profile.py slycopersicum):
  Fuentes RR et al. 2024 PLoS Genet 20:e1011336, doi:10.1371/journal.pgen.1011336, S2 Table (file s003):
  6,382 crossovers from pooled-pollen (gamete) sequencing of five F1 hybrids, S. lycopersicum x S. pimpinellifolium,
  S. chmielewskii, S. neorickii, S. habrochaites and S. pennellii; coordinates SL4.0 (Heinz 1706). One row per
  crossover interval (Start..End). Pollen pools: the number of meioses behind the calls is not given per pool, so
  there is no "# meioses" line and the density is crossovers per Mb (relative landscape only). The five hybrids are
  pooled with weight 1 each.
  S3 Table (s004, coldspots) is downloaded for reference only (not used).
Lift: SL4.0 (solgenomics.net build_4.00, S_lycopersicum_chromosomes.4.00.fa.gz, 235,901,169 bytes; SL4.0chNN ->
  NN without leading zero; ch00 not used) to SL3.0 with scripts/recomb_lift.py (+-250 bp flanks, minimap2 -x sr,
  MAPQ >= 30, >= 80% flank aligned, same chromosome). Both interval ends are lifted separately. A crossover is kept if
  both ends are placed and the lifted interval is not more than 2x the old width + 10 kb; because SL3.0 -> SL4.0
  reoriented some scaffolds, an interval whose two ends come out in reverse order is kept with its ends swapped
  when both ends lie on the minus strand (a reoriented block) and dropped otherwise. Counts in lift_summary.tsv.
Second check (README only): SolCAP SNP genetic maps of Sim SC et al. 2012 PLoS One 7:e40563,
  doi:10.1371/journal.pone.0040563: EXPIM 2012 (Moneymaker x S. pimpinellifolium LA0121, F2, Table S4, 4,491 SNPs) and
  EXPEN 2012 (Moneymaker x S. pennellii LA0716, F2, Table S3, 3,687 SNPs). Each SNP is placed on SL3.0 by aligning its
  Table S1 flanking sequence (~50 bp each side, first allele; minimap2 -x sr, MAPQ >= 30, >= 80% aligned, primary
  hit on the map's chromosome). Per chromosome, markers are put in physical order and only the longest run whose cM
  never decreases is kept (the others = order conflicts, counted); intervals between consecutive kept markers get
  weight = delta cM / 100 -> genetic_map_<name>.tsv (events format, "# meioses=1", i.e. cM/Mb).
Lift-bias check: each v2 call edge is carried back onto SL4.0 from the nearest placed breakpoint end (same strand
  offset); placement rate and breakpoint density inside vs outside the call are compared on SL4.0 (before) and SL3.0
  (after) -> lift_bias.tsv.

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_slycopersicum.py          (download, lift, events)
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_slycopersicum.py --maps   (Sim 2012 maps)
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_profile.py slycopersicum
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_slycopersicum.py --post   (README numbers)
"""
import subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
PY = "/home/jg2070/miniforge3/bin/python3"
REF = R / "scratch/recomb/refs"
DL = REF / "dl_sly"
O = R / "results/recombination/slycopersicum"
NEW = R / "scratch/slycopersicum/genome.fa"
OLD = REF / "sl4/SL4.fa"
O.mkdir(parents=True, exist_ok=True); DL.mkdir(parents=True, exist_ok=True); OLD.parent.mkdir(parents=True, exist_ok=True)
URLS = {
    "fuentes_s003": ("https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/"
                     "journal.pgen.1011336.s003", "2ce8a67b516c6752da12c661d05c30ad"),
    "fuentes_s004": ("https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/"
                     "journal.pgen.1011336.s004", "351da263427330f15652aa7e8b85c9d8"),
}
for t in ["s001", "s003", "s004"]:
    URLS[f"sim_{t}.xlsx"] = (f"https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/"
                             f"journal.pone.0040563.{t}", None)
SL4_URL = "https://solgenomics.net/ftp/tomato_genome/assembly/build_4.00/S_lycopersicum_chromosomes.4.00.fa.gz"


def sh(c):
    subprocess.run(c, shell=True, check=True)


def calls():
    c = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    return c[(c.species == "slycopersicum") & (c.version == "v2")].drop_duplicates("chromosome")


def post():
    sizes = {l.split()[0]: int(l.split()[1]) for l in open(R / "scratch/slycopersicum/chrom.sizes")}
    cl = calls().set_index("chromosome")
    cc = pd.read_csv(O / "compare_chrom.tsv", sep="\t", dtype={"chrom": str}).set_index("chrom")
    w = pd.read_csv(O / "co_windows.bed", sep="\t", header=None, names=["c", "s", "e", "v"], dtype={"c": str})
    ev = pd.read_csv(O / "events_by_hybrid.tsv", sep="\t", dtype={"chrom": str})
    rows, edges = [], []
    for c in cl.index:
        s, e = int(max(cl.loc[c, "peri_start"], 1)) - 1, int(cl.loc[c, "peri_end"])
        L = sizes[c]
        r = dict(chrom=c, call_mb=f"{s/1e6:.1f}-{e/1e6:.1f}",
                 lrr_mb=f"{cc.loc[c, 'lrr_start_mb']}-{cc.loc[c, 'lrr_end_mb']}")
        for h, g in [("all", ev)] + list(ev.groupby("hybrid")):
            g = g[g.chrom == c]; mid = (g.start + g.end) / 2; i = ((mid >= s) & (mid <= e)).sum()
            r[f"in_out_{h}"] = round((i / (e - s)) / max((len(g) - i) / (L - (e - s)), 1e-9), 3)
            r[f"n_{h}"] = len(g)
        rows.append(r)
        g = w[w.c == c]
        for side, x, sgn in [("left", s, -1), ("right", e, 1)]:
            if x <= 1 or x >= L - 1:
                continue
            out_ = g[(g.s >= min(x, x + sgn * 5e6)) & (g.e <= max(x, x + sgn * 5e6))].v.mean()
            in_ = g[(g.s >= min(x, x - sgn * 5e6)) & (g.e <= max(x, x - sgn * 5e6))].v.mean()
            edges.append(dict(chrom=c, edge=side, edge_mb=round(x / 1e6, 2), co_per_Mb_5Mb_outside=round(out_, 2),
                              co_per_Mb_5Mb_inside=round(in_, 2),
                              co_per_Mb_call=round(g[(g.s >= s) & (g.e <= e)].v.mean(), 3),
                              co_per_Mb_chrom=round(g.v.mean(), 2)))
    # genetic maps (Sim 2012): cM inside / outside the call, overlap-proportional
    for name in ["expim2012", "expen2012"]:
        gm = pd.read_csv(O / f"genetic_map_{name}.tsv", sep="\t", comment="#", dtype={"chrom": str})
        for r in rows:
            c = r["chrom"]; s, e = int(max(cl.loc[c, "peri_start"], 1)) - 1, int(cl.loc[c, "peri_end"])
            g = gm[gm.chrom == c]
            ov = np.clip(np.minimum(g.end, e) - np.maximum(g.start - 1, s), 0, None) / (g.end - g.start + 1)
            cin, ctot = (g.weight * ov).sum() * 100, g.weight.sum() * 100
            span = (g.start.min() - 1, g.end.max())          # only the marker-covered span counts as outside
            Lin = max(0, min(e, span[1]) - max(s, span[0])); Lout = (span[1] - span[0]) - Lin
            r[f"cM_{name}"] = round(ctot, 1); r[f"cM_in_{name}"] = round(cin, 1)
            r[f"in_out_{name}"] = round((cin / Lin) / ((ctot - cin) / Lout), 3) if Lin > 0 and Lout > 0 else np.nan
    pd.DataFrame(rows).to_csv(O / "post_summary.tsv", sep="\t", index=False)
    pd.DataFrame(edges).to_csv(O / "edges.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string()); print(pd.DataFrame(edges).to_string())


def place_snps():
    """SolCAP flanks (Sim 2012 Table S1) -> SL3.0 positions."""
    x = pd.read_excel(DL / "sim_s001.xlsx", header=1)
    fa, paf = O / "solcap_flanks.fa", O / "solcap_flanks.paf"
    off = {}
    with open(fa, "w") as f:
        for n, q in zip(x["SNP Name"], x["Flanking_Sequence"]):
            if not isinstance(q, str) or "[" not in q:
                continue
            l, rest = q.split("["); al, r = rest.split("]")
            f.write(f">{n}\n{l}{al.split('/')[0]}{r}\n"); off[n] = (len(l), len(l) + 1 + len(r))
    sh(f"/home/jg2070/minimap2/minimap2 -x sr -c --cs --secondary=no -t 6 {NEW} {fa} > {paf} 2> /dev/null")
    import re
    res = {}
    for l in open(paf):
        f = l.rstrip("\n").split("\t")
        q, qlen, qs, qe, strand, t, ts = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7])
        if q in res or "tp:A:P" not in f:
            continue
        if int(f[11]) < 30 or (qe - qs) < 0.8 * qlen:
            res[q] = None; continue
        o = off[q][0]; qo = o if strand == "+" else qlen - 1 - o
        qi = qs if strand == "+" else qlen - qe
        cs = next(y[5:] for y in f[12:] if y.startswith("cs:Z:")); ti, hit = ts, None
        for op_, val in re.findall(r"([:*+\-~])([A-Za-z0-9]+)", cs):
            if op_ == ":":
                k = int(val)
                if qi <= qo < qi + k:
                    hit = ti + (qo - qi); break
                qi += k; ti += k
            elif op_ == "*":
                if qi == qo:
                    hit = ti; break
                qi += 1; ti += 1
            elif op_ == "+":
                if qi <= qo < qi + len(val):
                    hit = ti; break
                qi += len(val)
            elif op_ in "-~":
                ti += len(val) if op_ == "-" else 0
        res[q] = None if hit is None else (t, hit + 1)
    fa.unlink(); paf.unlink()
    return {k: v for k, v in res.items() if v is not None}, len(off)


def lnds(v):
    """indices of a longest non-decreasing subsequence of v"""
    import bisect
    tails, tidx, prev = [], [], [-1] * len(v)
    for i, y in enumerate(v):
        j = bisect.bisect_right(tails, y)
        if j == len(tails):
            tails.append(y); tidx.append(i)
        else:
            tails[j] = y; tidx[j] = i
        prev[i] = tidx[j - 1] if j > 0 else -1
    out, i = [], tidx[-1] if tidx else -1
    while i >= 0:
        out.append(i); i = prev[i]
    return out[::-1]


def genetic_maps():
    pl, n_snp = place_snps()
    summ = []
    for name, t in [("expim2012", "s004"), ("expen2012", "s003")]:
        g = pd.read_excel(DL / f"sim_{t}.xlsx", header=1)
        g.columns = ["m", "lg", "cM"]
        n = {"map": name, "markers": len(g)}
        g["chrom"] = [pl.get(m, (None, None))[0] for m in g.m]
        g["pos"] = [pl.get(m, (None, None))[1] for m in g.m]
        g = g[g.chrom.notna()]; n["placed"] = len(g)
        g = g[g.chrom == g.lg.astype(int).astype(str)].copy(); n["placed_same_chrom"] = len(g)
        rows, n_conf = [], 0
        for c, h in g.groupby("chrom"):
            h = h.sort_values(["pos", "cM"]).reset_index(drop=True)
            k = lnds(h.cM.tolist()); n_conf += len(h) - len(k); h = h.loc[k]
            p, cm = h.pos.to_numpy(), h.cM.to_numpy()
            for i in range(len(h) - 1):
                if p[i + 1] > p[i]:
                    rows.append((c, int(p[i]), int(p[i + 1]), round((cm[i + 1] - cm[i]) / 100, 6)))
        n["order_conflicts_dropped"] = n_conf; n["used"] = n["placed_same_chrom"] - n_conf
        with open(O / f"genetic_map_{name}.tsv", "w") as f:
            f.write("# meioses=1\n")
            pd.DataFrame(rows, columns=["chrom", "start", "end", "weight"]).to_csv(f, sep="\t", index=False)
        summ.append(n)
    pd.DataFrame(summ).to_csv(O / "genetic_map_summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(), f"(SolCAP SNPs placed: {len(pl)}/{n_snp})")


def edge_profile(step=2):
    """density in STEP-Mb bins from -6 to +6 steps across each internal call edge (negative = outside the call)
    -> edge_profile.tsv (one row per edge, plus the median)"""
    w = pd.read_csv(O / "co_windows.bed", sep="\t", header=None, names=["c", "s", "e", "v"], dtype={"c": str})
    cl = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    cl = cl[(cl.species == "slycopersicum") & (cl.version == "v2")].drop_duplicates("chromosome")
    sizes = w.groupby("c").e.max(); K = np.arange(-6, 6); tab = {}
    for r in cl.itertuples():
        g = w[w.c == r.chromosome]; mid = (g.s + g.e) / 2
        for side, x, sgn in [("L", max(r.peri_start, 1) - 1, 1), ("R", r.peri_end, -1)]:
            if x <= 1 or x >= sizes[r.chromosome] - 1:
                continue
            d = (mid - x) * sgn / 1e6
            tab[f"{r.chromosome}{side}"] = [g.v[(d >= k * step) & (d < (k + 1) * step)].mean() for k in K]
    t = pd.DataFrame(tab, index=[f"{k * step:+d}Mb" for k in K]).T
    t.loc["median"] = t.median()
    t.round(2).to_csv(O / "edge_profile.tsv", sep="\t", index_label="edge")


if "--post" in sys.argv:
    post(); edge_profile(); sys.exit()

for f, (u, md5) in URLS.items():
    p = DL / f
    if not p.exists():
        sh(f"curl -sSL -o {p} '{u}'")
    got = subprocess.run(["md5sum", str(p)], capture_output=True, text=True).stdout.split()[0]
    assert md5 is None or got == md5, (f, got)
if "--maps" in sys.argv:
    genetic_maps(); sys.exit()
if not OLD.exists():
    sh(f"curl -sSL '{SL4_URL}' | gunzip -c > {OLD}")

cmap = O / "chrom_map.tsv"
cmap.write_text("".join(f"SL4.0ch{i:02d}\t{i}\n" for i in range(1, 13)))

fu = pd.read_excel(DL / "fuentes_s003", header=1)
fu.columns = ["chrom", "s", "e", "hybrid"]
fu = fu.dropna(subset=["chrom"])
fu["id"] = [f"F{i}" for i in range(len(fu))]
pos = pd.concat([fu[["chrom", "s", "id"]].rename(columns={"s": "pos"}).assign(end="s"),
                 fu[["chrom", "e", "id"]].rename(columns={"e": "pos"}).assign(end="e")])
pos["pos"] = pos.pos.astype(int)
inp, out = O / "lift_in.tsv", O / "lift_out.tsv"
pos.to_csv(inp, sep="\t", index=False)
r = subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(OLD), "--new", str(NEW), "--in", str(inp),
                    "--out", str(out), "--threads", "6", "--chrom-map", str(cmap)], capture_output=True, text=True)
sys.stderr.write(r.stderr); r.check_returncode()
(O / "lift.log").write_text(r.stderr.strip().splitlines()[-1] + "\n")
lo = pd.read_csv(out, sep="\t", dtype={"chrom": str, "new_chrom": str})
inp.unlink(); out.unlink()

S = lo[lo.end == "s"].set_index("id"); E = lo[lo.end == "e"].set_index("id")
m = fu.set_index("id").join(S[["new_chrom", "new_pos", "strand"]].rename(
        columns={"new_chrom": "cs", "new_pos": "ns", "strand": "ss"})) \
      .join(E[["new_chrom", "new_pos", "strand"]].rename(columns={"new_chrom": "ce", "new_pos": "ne", "strand": "se"}))
n = {"in": len(m)}
m = m[m["ns"].notna() & m["ne"].notna()].copy(); n["both_ends_placed"] = len(m)
rev = m["ns"] > m["ne"]
n["reversed_minus_strand_swapped"] = int((rev & (m.ss == "-") & (m.se == "-")).sum())
m = m[~rev | ((m.ss == "-") & (m.se == "-"))].copy(); n["order_ok"] = len(m)
a, b = m[["ns", "ne"]].min(axis=1).astype(int), m[["ns", "ne"]].max(axis=1).astype(int)
m["start"], m["end"] = a, b
m = m[(m["end"] - m["start"]) <= 2 * (m["e"] - m["s"]) + 10000]; n["width_ok"] = len(m)
m["chrom"] = m["cs"]
m[["chrom", "start", "end"]].sort_values(["chrom", "start"]).to_csv(O / "events.tsv", sep="\t", index=False)
m[["chrom", "start", "end", "hybrid"]].to_csv(O / "events_by_hybrid.tsv", sep="\t", index=False)
summ = pd.DataFrame([dict(dataset="Fuentes2024_pollen_all", **n)])
per_h = fu.groupby("hybrid").size().rename("in").to_frame().join(m.groupby("hybrid").size().rename("used"))
summ.to_csv(O / "lift_summary.tsv", sep="\t", index=False)
per_h.to_csv(O / "lift_summary_by_hybrid.tsv", sep="\t")

# ---- lift-bias check
sizes_old = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
sizes_new = {l.split()[0]: int(l.split()[1]) for l in open(R / "scratch/slycopersicum/chrom.sizes")}
rows = []
for c in calls().itertuples():
    oc = f"SL4.0ch{int(c.chromosome):02d}"
    ps, pe = int(max(c.peri_start, 1)), int(c.peri_end)
    p = lo[lo.new_chrom == c.chromosome]

    def back(x):
        k = (p.new_pos - x).abs().to_numpy().argmin()
        q = p.iloc[k]; return int(q.pos + (x - q.new_pos) * (1 if q.strand == "+" else -1))
    o_s, o_e = sorted([1 if ps <= 1 else back(ps), back(pe)])
    old = pos[pos.chrom == oc]
    old_in = ((old.pos >= o_s) & (old.pos <= o_e)).to_numpy()
    placed = old.set_index(["id", "end"]).index.isin(lo[lo.chrom == oc].set_index(["id", "end"]).index)
    new_in = ((p.new_pos >= ps) & (p.new_pos <= pe)).to_numpy()
    Lo_in, Ln_in = o_e - o_s + 1, pe - ps + 1
    rows.append(dict(chrom=c.chromosome, call_new=f"{ps}-{pe}", call_old_sl4=f"{o_s}-{o_e}",
                     ends_in_old=int(old_in.sum()), ends_out_old=int((~old_in).sum()),
                     placed_frac_in=round(placed[old_in].mean(), 4), placed_frac_out=round(placed[~old_in].mean(), 4),
                     dens_ratio_in_out_old=round((old_in.sum() / Lo_in) / ((~old_in).sum() / (sizes_old[oc] - Lo_in)), 4),
                     dens_ratio_in_out_new=round((new_in.sum() / Ln_in) / ((~new_in).sum() / (sizes_new[c.chromosome] - Ln_in)), 4)))
pd.DataFrame(rows).to_csv(O / "lift_bias.tsv", sep="\t", index=False)
print(summ.to_string()); print(per_h.to_string()); print(pd.DataFrame(rows).to_string())
