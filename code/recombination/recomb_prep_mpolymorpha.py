#!/usr/bin/env python3
"""Marchantia polymorpha recombination-rate map on MpTak1 v7.1 (Ensembl Plants 60; scratch/mpolymorpha/genome.fa,
chromosomes 1..8) for the recombination check of the pericentromere calls (Robin, via Jacob, 2026-12-10; brief
scratch/recomb/BRIEF.md).

Source: Beaulieu C, Libourel C, ... Bonhomme M, Delaux P-M (2025) Nat Genet 57:729-740,
  doi:10.1038/s41588-024-02071-4. ReLERNN (deep-learning, LD-based) recombination-rate map from 104 M. polymorpha
  ssp. ruderalis accessions (reads NCBI PRJNA931118), ~21-22-kb windows, rate per bp per generation, on MpTak v6.1.
  https://marchantia.info/variants/data/bigwig/recomb_rate_ReLERNN.bw (142,234 bytes).
  This is a POPULATION (historical, LD-based) rate, not counted meiotic crossovers, and has no meiosis count.
  Sex chromosomes (chrU / chrV) and unplaced scaffolds are left out.
Rate units: per-bp rate r converted to cM/Mb as r x 1e8 (1 cM/Mb = 1e-8 per bp), written to rate.bed (0-based).
Old assembly: MpTak v6.1, https://marchantia.info/variants/data/reference_genome/MpTak_v6.1.genome.fasta
  (226,557,936 bytes), the reference the ReLERNN map was built on.
Lift: each window's first and last base are lifted v6.1 -> v7.1 with scripts/recomb_lift.py (+-250 bp flanks,
  minimap2 -x sr, MAPQ >= 30, >= 80% aligned, --chrom-map chrN -> N). A window is kept if both ends are placed and
  the lifted window is 0.5-2x its v6.1 width (ends in reverse order = inverted block: swapped). Counts in
  lift_summary.tsv.
Lift-bias check: a v6.1 grid (one point every 2 kb on chr1..8) is lifted the same way; each v7.1 call edge is
  carried back to v6.1 via the nearest placed grid point (same-strand offset); then the placement rate of the grid
  and of the ReLERNN windows inside vs outside the call (on v6.1), the coverage of the v7.1 call by lifted v6.1
  sequence (lifted grid points per 2 kb, 1 = complete), and the mean rate inside/outside the call on v6.1 (before)
  and v7.1 (after) -> lift_bias.tsv.
Second check (README): Diop SI et al. 2020 Plant J 101:1378-1396, doi:10.1111/tpj.14638, ddRAD Tak-1 x IrchF genetic
  map, figshare 10.6084/m9.figshare.7803626 - see README for whether it was usable.

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_mpolymorpha.py          (download, lift, rate.bed)
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_profile.py mpolymorpha
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_mpolymorpha.py --post   (edge table for README)
"""
import subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
PY = "/home/jg2070/miniforge3/bin/python3"
PYBW = "/home/jg2070/miniforge3/envs/deeptools/bin/python3"     # has pyBigWig
SAM = "/home/jg2070/miniforge3/envs/teltrack/bin/samtools"
REF = R / "scratch/recomb/refs/mpoly_v61"
O = R / "results/recombination/mpolymorpha"
NEW = R / "scratch/mpolymorpha/genome.fa"
OLD = REF / "MpTak_v6.1.genome.fasta"
BW = REF / "recomb_rate_ReLERNN.bw"
URLS = {BW: ("https://marchantia.info/variants/data/bigwig/recomb_rate_ReLERNN.bw", 142234),
        OLD: ("https://marchantia.info/variants/data/reference_genome/MpTak_v6.1.genome.fasta", 226557936)}
SP = "mpolymorpha"
CHR = [f"chr{i}" for i in range(1, 9)]
O.mkdir(parents=True, exist_ok=True); REF.mkdir(parents=True, exist_ok=True)


def sh(c):
    subprocess.run(c, shell=True, check=True)


def calls():
    c = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    return c[(c.species == SP) & (c.version == "v2")].drop_duplicates("chromosome")


def lift(inp, out, log):
    r = subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(OLD), "--new", str(NEW), "--in", str(inp),
                        "--out", str(out), "--threads", "6", "--chrom-map", str(O / "chrom_map.tsv")],
                       capture_output=True, text=True)
    sys.stderr.write(r.stderr); r.check_returncode()
    log.append(r.stderr.strip().splitlines()[-1])
    lo = pd.read_csv(out, sep="\t", dtype={"chrom": str, "new_chrom": str})
    inp.unlink(); out.unlink()
    return lo


def post():
    sizes = {l.split()[0]: int(l.split()[1]) for l in open(R / f"scratch/{SP}/chrom.sizes")}
    w = pd.read_csv(O / "co_windows.bed", sep="\t", header=None, names=["c", "s", "e", "v"], dtype={"c": str})
    cen = pd.read_csv(R / f"config/centromeres/{SP}.tsv", sep="\t", dtype={"chrom": str}).set_index("chrom")
    rows = []
    for k in calls().itertuples():
        c, s, e, L = k.chromosome, int(max(k.peri_start, 1)) - 1, int(k.peri_end), sizes[k.chromosome]
        g = w[w.c == c]
        cm = (cen.loc[c].cen_start + cen.loc[c].cen_end) / 2
        r = dict(chrom=c, call_mb=f"{s/1e6:.2f}-{e/1e6:.2f}", cen_mb=round(cm / 1e6, 2), cen_in_call=bool(s <= cm <= e),
                 cM_per_Mb_call=round(g[(g.s >= s) & (g.e <= e)].v.mean(), 3), cM_per_Mb_chrom=round(g.v.mean(), 3),
                 cM_per_Mb_cen_1Mb=round(g[(g.e > cm - 5e5) & (g.s < cm + 5e5)].v.mean(), 3))
        for side, xx, sgn in [("left", s, -1), ("right", e, 1)]:
            if xx <= 1 or xx >= L - 1:
                r[f"{side}_out_2Mb"] = r[f"{side}_in_1Mb"] = np.nan; continue
            r[f"{side}_out_2Mb"] = round(g[(g.s >= min(xx, xx + sgn * 2e6)) & (g.e <= max(xx, xx + sgn * 2e6))].v.mean(), 3)
            r[f"{side}_in_1Mb"] = round(g[(g.s >= min(xx, xx - sgn * 1e6)) & (g.e <= max(xx, xx - sgn * 1e6))].v.mean(), 3)
        rows.append(r)
    t = pd.DataFrame(rows); t.to_csv(O / "edges.tsv", sep="\t", index=False); print(t.to_string())


if "--post" in sys.argv:
    post(); sys.exit()

for p, (u, size) in URLS.items():
    if not p.exists():
        sh(f"curl -sSL -o {p} {u}")
    assert p.stat().st_size == size, (p, p.stat().st_size)
if not Path(str(OLD) + ".fai").exists():
    sh(f"{SAM} faidx {OLD}")
sizes_old = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
sizes_new = {l.split()[0]: int(l.split()[1]) for l in open(R / f"scratch/{SP}/chrom.sizes")}
(O / "chrom_map.tsv").write_text("".join(f"chr{i}\t{i}\n" for i in range(1, 9)))

# ---- bigwig -> intervals (v6.1, 0-based half-open)
iv = REF / "relernn_v61.tsv"
sh(f"{PYBW} -I -c \"import pyBigWig,sys; b=pyBigWig.open(sys.argv[1]); o=open(sys.argv[2],'w'); "
   f"o.write('chrom\\tstart\\tend\\trate\\n'); "
   f"[o.write(f'{{c}}\\t{{s}}\\t{{e}}\\t{{v}}\\n') for c in b.chroms() for s,e,v in (b.intervals(c) or [])]\" {BW} {iv}")
d = pd.read_csv(iv, sep="\t")
n = {"windows_all": len(d), "windows_chrUV_unplaced_dropped": int((~d.chrom.isin(CHR)).sum())}
d = d[d.chrom.isin(CHR)].reset_index(drop=True)
d["cM_per_Mb"] = d.rate * 1e8
d["id"] = [f"W{i}" for i in range(len(d))]
n["windows_chr1_8"] = len(d)
log = []
pos = pd.concat([d[["chrom", "id"]].assign(pos=d.start + 1, end="s"), d[["chrom", "id"]].assign(pos=d.end, end="e")])
pos.to_csv(O / "lift_in.tsv", sep="\t", index=False)
lo = lift(O / "lift_in.tsv", O / "lift_out.tsv", log)
S = lo[lo.end == "s"].set_index("id")[["new_chrom", "new_pos", "strand"]].rename(
    columns={"new_chrom": "cs", "new_pos": "n_s", "strand": "ss"})
E = lo[lo.end == "e"].set_index("id")[["new_chrom", "new_pos", "strand"]].rename(
    columns={"new_chrom": "ce", "new_pos": "n_e", "strand": "se"})
m = d.set_index("id").join(S).join(E)
m["old_w"] = m.end - m.start
m["new_w"] = (m.n_e - m.n_s).abs() + 1
m["reason"] = np.select([m.n_s.isna() | m.n_e.isna(), m.cs != m.ce,
                         (m.new_w > 2 * m.old_w) | (m.new_w < 0.5 * m.old_w)],
                        ["end_unplaced", "ends_on_different_chromosomes", "width_changed_gt_2x"], default="kept")
n.update(m.reason.value_counts().to_dict())
k = m[m.reason == "kept"].copy()
n["reversed_swapped"] = int((k.n_s > k.n_e).sum())
k["s0"] = k[["n_s", "n_e"]].min(axis=1).astype(int) - 1; k["e0"] = k[["n_s", "n_e"]].max(axis=1).astype(int)
k = k.sort_values(["cs", "s0"])
k[["cs", "s0", "e0", "cM_per_Mb"]].to_csv(O / "rate.bed", sep="\t", header=False, index=False)
m.reset_index()[["id", "chrom", "start", "end", "cM_per_Mb", "cs", "n_s", "n_e", "reason"]].rename(
    columns={"chrom": "v61_chrom", "start": "v61_start0", "end": "v61_end", "cs": "v71_chrom", "n_s": "v71_first",
             "n_e": "v71_last"}).to_csv(O / "windows_lift.tsv.gz", sep="\t", index=False)
summ = pd.DataFrame([n]); summ.to_csv(O / "lift_summary.tsv", sep="\t", index=False)
iv.unlink()

# ---- lift-bias check: v6.1 grid every 2 kb
grid = pd.concat([pd.DataFrame({"chrom": c, "pos": np.arange(1000, sizes_old[c], 2000)}) for c in CHR])
grid.to_csv(O / "lift_in.tsv", sep="\t", index=False)
gl = lift(O / "lift_in.tsv", O / "lift_out.tsv", log)
(O / "lift.log").write_text("window ends: " + log[0] + "\nv6.1 2-kb grid: " + log[1] + "\n")
gl.to_csv(O / "grid_lift.tsv.gz", sep="\t", index=False)
rows = []
for c in calls().itertuples():
    nc = c.chromosome; oc = f"chr{nc}"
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
    mo = m[m.chrom == oc]; mid = (mo.start + mo.end) / 2
    w_in = ((mid >= o_s) & (mid <= o_e)).to_numpy()
    w_kept = (mo.reason == "kept").to_numpy()
    kn = k[k.cs == nc]; nmid = (kn.s0 + kn.e0) / 2; n_in = ((nmid >= ps) & (nmid <= pe)).to_numpy()
    Ln_in = pe - ps + 1
    gv_in = ((p.new_pos >= ps) & (p.new_pos <= pe)).sum()
    rows.append(dict(chrom=nc, call_v71=f"{ps}-{pe}", call_v61=f"{o_s}-{o_e}",
                     grid_placed_in=round(g_pl[g_in].mean(), 3) if g_in.any() else np.nan,
                     grid_placed_out=round(g_pl[~g_in].mean(), 3),
                     v71_cov_by_v61_in=round(gv_in / (Ln_in / 2000), 3),
                     v71_cov_by_v61_out=round((len(p) - gv_in) / ((sizes_new[nc] - Ln_in) / 2000), 3),
                     windows_in_v61=int(w_in.sum()), windows_kept_in=round(w_kept[w_in].mean(), 3) if w_in.any() else np.nan,
                     windows_kept_out=round(w_kept[~w_in].mean(), 3),
                     rate_in_out_v61=round(mo.cM_per_Mb[w_in].mean() / mo.cM_per_Mb[~w_in].mean(), 3) if w_in.any() else np.nan,
                     rate_in_out_v61_kept_only=round(mo.cM_per_Mb[w_in & w_kept].mean() / mo.cM_per_Mb[~w_in & w_kept].mean(), 3)
                     if (w_in & w_kept).any() else np.nan,
                     rate_in_out_v71=round(kn.cM_per_Mb[n_in].mean() / kn.cM_per_Mb[~n_in].mean(), 3) if n_in.any() else np.nan))
lb = pd.DataFrame(rows); lb.to_csv(O / "lift_bias.tsv", sep="\t", index=False)
print(summ.to_string()); print(lb.to_string())
print("lift-bias medians:", lb.drop(columns=["chrom", "call_v71", "call_v61"]).median().round(3).to_dict())
