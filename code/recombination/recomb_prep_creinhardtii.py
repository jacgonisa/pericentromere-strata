#!/usr/bin/env python3
"""Chlamydomonas reinhardtii crossovers on CC-4532 v6.0 (scratch/creinhardtii/genome.fa, chromosome_01..17) for the
recombination check of the pericentromere calls (Robin, via Jacob, 2026-12-10; brief scratch/recomb/BRIEF.md).

Source: Liu H, Huang J, Sun X, ... Hurst LD, Tian D, Yang S (2018) Nat Ecol Evol 2:164-173,
  doi:10.1038/s41559-017-0372-7. Whole-genome-sequenced full tetrads: 27 tetrads (108 spores) from 3 crosses,
  CC-124 x CC-1010 (6 tetrads, "A"), CC-2935 x CC-2936 (12, "C"), CC-408 x CC-2936 (9, "E"); reads PRJNA373800 /
  PRJNA374752. Events table https://gattaca.nju.edu.cn/data/Tetrads/All.events.June.2021.xlsx (571,475 bytes),
  sheet "algae.co": 611 crossovers, each given once with its two reciprocal recombinant spores (left and right
  flanking markers in each spore), positions on the JGI v5 assembly (v5.5 release, chromosome_N).
  One row = one crossover in one tetrad (= one meiosis) -> "# meioses=27", weight 1.
  The interval used is the union of the two spores' flanking-marker intervals (they differ for 243 COs, where a
  CO-associated gene conversion or a missing marker shifts one flank).
Old assembly: NCBI GCA_000002595.3 "Chlamydomonas_reinhardtii_v5.5" (= GCF_000002595.2), fetched with NCBI
  `datasets`; sequences renamed to their sequence_report "sequenceName" (chromosome_1..17, scaffold_18..53), which
  are the names used by Liu et al. (all 611 COs on chromosome_1..17; every position <= chromosome length).
Lift: scripts/recomb_lift.py (+-250 bp flanks, minimap2 -x sr, MAPQ >= 30, >= 80% aligned), no --chrom-map so that
  v5 misassemblies show up: each flank (left, right) is lifted separately. A CO is kept if both flanks are placed on
  the same v6 chromosome, that chromosome is the expected one (chromosome_N -> chromosome_0N), and the lifted width
  is <= 2 x the v5 width + 50 kb. Dropped COs are listed in dropped.tsv with the reason (one flank unplaced; flanks on
  different v6 chromosomes; on an unexpected chromosome; too far apart = v5 misassembly / rearrangement).
  Ends in reverse order are swapped (inverted v5 blocks), counted in lift_summary.tsv.
Lift-bias check: a v5 grid (one point every 2 kb on chromosome_1..17) is lifted the same way; each v6 call edge is
  carried back to v5 via the nearest placed grid point on the same v6 chromosome (same-strand offset); then
  (a) the placement rate of grid points and of CO flanks inside vs outside the call on v5, and (b) the CO-flank
  density inside/outside the call before (v5) and after (v6) lifting, and (c) how much of the v6 call has a v5
  counterpart on the same chromosome (lifted grid points per 2 kb of v6, 1 = complete) -> lift_bias.tsv.

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_creinhardtii.py          (download, lift, events)
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_profile.py creinhardtii
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_creinhardtii.py --post   (edge table for README)
"""
import json, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
PY = "/home/jg2070/miniforge3/bin/python3"
SAM = "/home/jg2070/miniforge3/envs/teltrack/bin/samtools"
REF = R / "scratch/recomb/refs/chlamy_liu2018"
O = R / "results/recombination/creinhardtii"
NEW = R / "scratch/creinhardtii/genome.fa"
OLD = REF / "v55.fa"
XLSX = REF / "All.events.June.2021.xlsx"
URL = "https://gattaca.nju.edu.cn/data/Tetrads/All.events.June.2021.xlsx"
SP = "creinhardtii"
O.mkdir(parents=True, exist_ok=True); REF.mkdir(parents=True, exist_ok=True)


def sh(c):
    subprocess.run(c, shell=True, check=True)


def v6(c):            # chromosome_7 -> chromosome_07
    return f"chromosome_{int(c.split('_')[1]):02d}"


def calls():
    c = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    return c[(c.species == SP) & (c.version == "v2")].drop_duplicates("chromosome")


def lift(inp, out, log):
    r = subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(OLD), "--new", str(NEW), "--in", str(inp),
                        "--out", str(out), "--threads", "6"], capture_output=True, text=True)
    sys.stderr.write(r.stderr); r.check_returncode()
    log.append(r.stderr.strip().splitlines()[-1])
    lo = pd.read_csv(out, sep="\t", dtype={"chrom": str, "new_chrom": str})
    inp.unlink(); out.unlink()
    return lo


def post():
    sizes = {l.split()[0]: int(l.split()[1]) for l in open(R / f"scratch/{SP}/chrom.sizes")}
    w = pd.read_csv(O / "co_windows.bed", sep="\t", header=None, names=["c", "s", "e", "v"])
    ev = pd.read_csv(O / "events.tsv", sep="\t", comment="#")
    cen = pd.read_csv(R / f"config/centromeres/{SP}.tsv", sep="\t").set_index("chrom")
    rows = []
    for k in calls().itertuples():
        c, s, e, L = k.chromosome, int(max(k.peri_start, 1)) - 1, int(k.peri_end), sizes[k.chromosome]
        g = w[w.c == c]; x = ev[ev.chrom == c]; mid = (x.start + x.end) / 2
        n_in = int(((mid >= s) & (mid <= e)).sum())
        cm = (cen.loc[c].cen_start + cen.loc[c].cen_end) / 2
        r = dict(chrom=c, call_mb=f"{s/1e6:.2f}-{e/1e6:.2f}", cen_mb=round(cm / 1e6, 2),
                 cen_in_call=bool(s <= cm <= e), n_co=len(x), n_co_mid_in_call=n_in,
                 exp_in_call=round(len(x) * (e - s) / L, 1),
                 cM_per_Mb_call=round(g[(g.s >= s) & (g.e <= e)].v.mean(), 2), cM_per_Mb_chrom=round(g.v.mean(), 2))
        for side, xx, sgn in [("left", s, -1), ("right", e, 1)]:
            if xx <= 1 or xx >= L - 1:
                r[f"{side}_out_1Mb"] = r[f"{side}_in_0.25Mb"] = np.nan; continue
            r[f"{side}_out_1Mb"] = round(g[(g.s >= min(xx, xx + sgn * 1e6)) & (g.e <= max(xx, xx + sgn * 1e6))].v.mean(), 2)
            r[f"{side}_in_0.25Mb"] = round(g[(g.s >= min(xx, xx - sgn * 2.5e5)) & (g.e <= max(xx, xx - sgn * 2.5e5))].v.mean(), 2)
        rows.append(r)
    t = pd.DataFrame(rows); t.to_csv(O / "edges.tsv", sep="\t", index=False); print(t.to_string())


if "--post" in sys.argv:
    post(); sys.exit()

# ---- downloads
if not XLSX.exists():
    sh(f"curl -sSL -o {XLSX} {URL}")
assert XLSX.stat().st_size == 571475, XLSX.stat().st_size
if not OLD.exists():
    z = REF / "v55.zip"
    sh(f"/home/jg2070/miniforge3/bin/datasets download genome accession GCA_000002595.3 --include genome,seq-report "
       f"--filename {z} && unzip -o -q {z} -d {REF}/v55")
    d = REF / "v55/ncbi_dataset/data/GCA_000002595.3"
    m = {json.loads(l)["genbankAccession"]: json.loads(l)["sequenceName"] for l in open(d / "sequence_report.jsonl")}
    with open(OLD, "w") as f:
        for l in open(next(d.glob("*_genomic.fna"))):
            f.write(">" + m[l[1:].split()[0]] + "\n" if l[0] == ">" else l)
    sh(f"rm -rf {z} {d}/*_genomic.fna")
if not Path(str(OLD) + ".fai").exists():
    sh(f"{SAM} faidx {OLD}")
sizes_old = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
sizes_new = {l.split()[0]: int(l.split()[1]) for l in open(R / f"scratch/{SP}/chrom.sizes")}

# ---- crossovers
d = pd.read_excel(XLSX, sheet_name="algae.co")
d.columns = ["s1", "c1", "l1", "c1b", "r1", "w1", "s2", "c2", "l2", "c2b", "r2", "w2", "type"]
d["tetrad"] = d.s1.str.strip().str.split(".").str[0]
d["cross"] = d.tetrad.str[0].map({"A": "CC-124xCC-1010", "C": "CC-2935xCC-2936", "E": "CC-408xCC-2936"})
assert (d.c1 == d.c1b).all() and (d.c1 == d.c2).all() and (d.c2 == d.c2b).all()
d["chrom"] = d.c1
d["s"] = d[["l1", "l2"]].min(axis=1).astype(int); d["e"] = d[["r1", "r2"]].max(axis=1).astype(int)
assert all(d.e <= d.chrom.map(sizes_old))
d["id"] = [f"CO{i}" for i in range(len(d))]
n_tet = d.tetrad.nunique(); assert n_tet == 27, n_tet
log = []
pos = pd.concat([d[["chrom", "s", "id"]].rename(columns={"s": "pos"}).assign(end="s"),
                 d[["chrom", "e", "id"]].rename(columns={"e": "pos"}).assign(end="e")])
pos.to_csv(O / "lift_in.tsv", sep="\t", index=False)
lo = lift(O / "lift_in.tsv", O / "lift_out.tsv", log)

S = lo[lo.end == "s"].set_index("id")[["new_chrom", "new_pos", "strand"]].rename(
    columns={"new_chrom": "cs", "new_pos": "n_s", "strand": "ss"})
E = lo[lo.end == "e"].set_index("id")[["new_chrom", "new_pos", "strand"]].rename(
    columns={"new_chrom": "ce", "new_pos": "n_e", "strand": "se"})
m = d.set_index("id").join(S).join(E)
m["exp"] = m.chrom.map(v6)
m["new_w"] = (m.n_e - m.n_s).abs()
m["old_w"] = m.e - m.s
reason = np.select(
    [m.n_s.isna() & m.n_e.isna(), m.n_s.isna() | m.n_e.isna(), m.cs != m.ce, m.cs != m.exp,
     m.new_w > 2 * m.old_w + 50000],
    ["both_flanks_unplaced", "one_flank_unplaced", "flanks_on_different_v6_chromosomes", "unexpected_v6_chromosome",
     "flanks_too_far_apart"], default="kept")
m["reason"] = reason
n = {"crossovers_in": len(m), "tetrads": n_tet}
n.update(m.reason.value_counts().to_dict())
k = m[m.reason == "kept"].copy()
n["reversed_swapped"] = int((k.n_s > k.n_e).sum())
k["start"] = k[["n_s", "n_e"]].min(axis=1).astype(int); k["end"] = k[["n_s", "n_e"]].max(axis=1).astype(int)
k["chrom"] = k.cs
with open(O / "events.tsv", "w") as f:
    f.write(f"# meioses={n_tet}\n")
    k[["chrom", "start", "end"]].sort_values(["chrom", "start"]).to_csv(f, sep="\t", index=False)
k[["chrom", "start", "end", "tetrad", "cross", "old_w"]].rename(columns={"old_w": "v5_width"}).sort_values(
    ["chrom", "start"]).to_csv(O / "events_by_tetrad.tsv", sep="\t", index=False)
m[m.reason != "kept"].reset_index()[["id", "tetrad", "cross", "chrom", "s", "e", "cs", "n_s", "ce", "n_e", "reason"]] \
    .rename(columns={"chrom": "v5_chrom", "s": "v5_left", "e": "v5_right", "cs": "v6_chrom_left", "n_s": "v6_left",
                     "ce": "v6_chrom_right", "n_e": "v6_right"}).to_csv(O / "dropped.tsv", sep="\t", index=False)
summ = pd.DataFrame([n]); summ.to_csv(O / "lift_summary.tsv", sep="\t", index=False)
per_cross = m.groupby("cross").apply(lambda g: pd.Series(dict(tetrads=g.tetrad.nunique(), cos=len(g),
                                                               kept=(g.reason == "kept").sum(),
                                                               median_v5_width=g.old_w.median())))
per_cross.to_csv(O / "lift_summary_by_cross.tsv", sep="\t")

# ---- lift-bias check: v5 grid every 2 kb
grid = pd.concat([pd.DataFrame({"chrom": c, "pos": np.arange(1000, sizes_old[c], 2000)})
                  for c in sizes_old if c.startswith("chromosome_")])
grid.to_csv(O / "lift_in.tsv", sep="\t", index=False)
gl = lift(O / "lift_in.tsv", O / "lift_out.tsv", log)
gl = gl[gl.new_chrom == gl.chrom.map(v6)]
(O / "lift.log").write_text("crossover flanks: " + log[0] + "\nv5 2-kb grid: " + log[1] + "\n")
gl.to_csv(O / "grid_lift.tsv.gz", sep="\t", index=False)
rows = []
for c in calls().itertuples():
    nc = c.chromosome; oc = f"chromosome_{int(nc.split('_')[1])}"
    ps, pe = int(max(c.peri_start, 1)), int(c.peri_end)
    p = gl[gl.new_chrom == nc]

    def back(x):
        q = p.iloc[(p.new_pos - x).abs().to_numpy().argmin()]
        return int(q.pos + (x - q.new_pos) * (1 if q.strand == "+" else -1))
    o_s = 1 if ps <= 1 else back(ps)
    o_e = sizes_old[oc] if pe >= sizes_new[nc] - 1 else back(pe)
    o_s, o_e = sorted([max(1, o_s), min(sizes_old[oc], o_e)])
    g_old = grid[grid.chrom == oc]
    g_in = ((g_old.pos >= o_s) & (g_old.pos <= o_e)).to_numpy()
    g_pl = g_old.pos.isin(p.pos).to_numpy()
    old = pos[pos.chrom == oc]
    o_in = ((old.pos >= o_s) & (old.pos <= o_e)).to_numpy()
    placed = old.set_index(["id", "end"]).index.isin(
        lo[(lo.chrom == oc) & (lo.new_chrom == nc)].set_index(["id", "end"]).index)
    q = lo[(lo.new_chrom == nc)]
    new_in = ((q.new_pos >= ps) & (q.new_pos <= pe)).to_numpy()
    Lo_in, Ln_in = o_e - o_s + 1, pe - ps + 1
    gv_in = ((p.new_pos >= ps) & (p.new_pos <= pe)).sum()   # v6 coverage by lifted v5 grid points (1 = every 2 kb)
    rows.append(dict(chrom=nc, call_v6=f"{ps}-{pe}", call_v5=f"{o_s}-{o_e}",
                     grid_placed_in=round(g_pl[g_in].mean(), 3) if g_in.any() else np.nan,
                     grid_placed_out=round(g_pl[~g_in].mean(), 3),
                     v6_cov_by_v5_in=round(gv_in / (Ln_in / 2000), 3),
                     v6_cov_by_v5_out=round((len(p) - gv_in) / ((sizes_new[nc] - Ln_in) / 2000), 3),
                     flanks_in_v5=int(o_in.sum()), flanks_out_v5=int((~o_in).sum()),
                     flank_placed_in=round(placed[o_in].mean(), 3) if o_in.any() else np.nan,
                     flank_placed_out=round(placed[~o_in].mean(), 3),
                     flank_dens_in_out_v5=round((o_in.sum() / Lo_in) / ((~o_in).sum() / (sizes_old[oc] - Lo_in)), 3),
                     flank_dens_in_out_v6=round((new_in.sum() / Ln_in) / ((~new_in).sum() / (sizes_new[nc] - Ln_in)), 3)))
lb = pd.DataFrame(rows); lb.to_csv(O / "lift_bias.tsv", sep="\t", index=False)
print(summ.to_string()); print(per_cross.to_string()); print(lb.to_string())
print("lift-bias medians:", lb.drop(columns=["chrom", "call_v6", "call_v5"]).median().round(3).to_dict())
