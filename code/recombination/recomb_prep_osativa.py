#!/usr/bin/env python3
"""Rice crossovers on our T2T-NIP assembly (AGIS1.0, GCA_034140825.1) for the recombination check of the v2
pericentromere calls (Robin, via Jacob, 2026-12-10).

Source: Chen M, Hua H, Yin C, Li H, Wang Z, Huang X, Qiu J, Wei X (2026) The genomic landscape of recombination in
rice revealed by a large nested association mapping population. New Phytol 251:2295-2299, doi:10.1111/nph.71271.
Data: figshare doi:10.6084/m9.figshare.31881931 ("Rice Recombination Site Information"), file
recombination_samples.txt (https://ndownloader.figshare.com/files/63259903, 14,296,691 bytes,
md5 439a2c6917d2c0412072c1dec6c2a328). Columns Chr, Pos, Sample...: one row per DISTINCT position (510,259 rows) and
one or more line names per row (ragged; 512,454 crossovers in all), 16,019 lines in 16 families (N1-N15, Nx).
The paper itself is behind the publisher (403); what the file holds was worked out from the data:
  - Positions are bp breakpoints on Nipponbare IRGSP-1.0 (max per chromosome just under IRGSP-1.0 lengths). For one
    line checked against the deposited 100-kb bin genotype matrix (final_N1.bin.list.map), every listed position sits
    inside the 100-kb bin where the line's genotype switches (A/B/H), i.e. each position is the point estimate of
    one parental-genotype switch (one crossover) in one line, including switches into/out of residual heterozygous
    segments. We treat each as a point (start = end); the breakpoint resolution of the sequencing-based genotyping is
    not given in the deposited files.
  - Population: homozygous lines from crosses of 16 founders to a common parent (Huanghuazhan, per the survey), so
    RILs. Residual heterozygosity in the N1 bin matrix is 2.8% of calls (~F6). 32.0 crossovers per line on average
    (512,454 / 16,019), ~2 x the ~15 crossovers of one rice meiosis (~1,500 cM map): a selfed RIL carries ~2x the
    single-meiosis map, so we count 2 meioses per line => # meioses = 32,038 (then density is in cM/Mb).
Lift: each distinct position, IRGSP-1.0 (Ensembl Plants dna_sm, already at scratch/osativa/ref_genome.fa) ->
T2T-NIP with scripts/recomb_lift.py (+-250 bp, MAPQ >= 30, same chromosome required). Placed positions whose offset
(new - old) departs by > 0.5 Mb from the median offset of their 50 nearest placed neighbours are dropped as
off-diagonal (counted). Lift-bias check: unplaced positions get a T2T coordinate by interpolation between placed
neighbours; placement rate inside vs outside the v2 call is then compared.

  usage: python3 scripts/recomb_prep_osativa.py      (from the repo root; ~2 min with 6 threads)
"""
import hashlib, subprocess, sys, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
SP = "osativa"
OUT = R / "results/recombination" / SP
REF = R / "scratch/recomb/refs/rice_nam"
OLD = R / "scratch/osativa/ref_genome.fa"          # IRGSP-1.0, Ensembl Plants Oryza_sativa.IRGSP-1.0.dna_sm.toplevel
NEW = R / "scratch/osativa/genome.fa"
PY = "/home/jg2070/miniforge3/bin/python3"
URL, MD5 = "https://ndownloader.figshare.com/files/63259903", "439a2c6917d2c0412072c1dec6c2a328"
OUT.mkdir(parents=True, exist_ok=True); REF.mkdir(parents=True, exist_ok=True)

# 1. download
f = REF / "recombination_samples.txt"
if not f.exists():
    urllib.request.urlretrieve(URL, f)
assert hashlib.md5(f.read_bytes()).hexdigest() == MD5, "md5 mismatch"
fai = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
assert fai["1"] == 43270923 and fai["12"] == 27531856, "old assembly is not IRGSP-1.0"

# 2. ragged rows -> one row per crossover
rows = []
for i, l in enumerate(open(f)):
    if i == 0:
        continue
    x = l.rstrip("\n").split("\t")
    for s in x[2:]:
        if s:
            rows.append((x[0], int(x[1]), s.replace(".rlt.bin", "")))
co = pd.DataFrame(rows, columns=["chrom", "pos", "line"])
n_lines = co.line.nunique(); meioses = 2 * n_lines
pos = co[["chrom", "pos"]].drop_duplicates().sort_values(["chrom", "pos"])
print(f"crossovers {len(co)}, distinct positions {len(pos)}, lines {n_lines}, meioses {meioses}", file=sys.stderr)

# 3. lift distinct positions
pin, pout, cmap = OUT / "lift_in.tsv", OUT / "lift_out.tsv", OUT / "chrom_map.tsv"
pos.to_csv(pin, sep="\t", index=False)
cmap.write_text("".join(f"{c}\t{c}\n" for c in map(str, range(1, 13))))
if not pout.exists():
    subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(OLD), "--new", str(NEW), "--in", str(pin),
                    "--out", str(pout), "--threads", "6", "--chrom-map", str(cmap)], check=True)
L = pd.read_csv(pout, sep="\t", dtype={"chrom": str, "new_chrom": str})


def drop_offdiag(L, k=50, tol=5e5):
    """Flag placed positions whose offset departs > tol from the median offset of their k nearest placed neighbours."""
    keep = np.ones(len(L), bool)
    L = L.sort_values(["chrom", "pos"]).reset_index(drop=True)
    for c, g in L.groupby("chrom"):
        off = (g.new_pos - g.pos).to_numpy(); n = len(off)
        med = np.array([np.median(off[max(0, i - k // 2): i + k // 2 + 1]) for i in range(n)])
        keep[g.index] = np.abs(off - med) <= tol
    return L[keep], int((~keep).sum())


L, n_off = drop_offdiag(L)
print(f"off-diagonal lifted positions dropped: {n_off}", file=sys.stderr)

# 4. events.tsv
ev = co.merge(L[["chrom", "pos", "new_chrom", "new_pos"]], on=["chrom", "pos"])
ev = ev.sort_values(["new_chrom", "new_pos"], key=lambda s: s.astype(int) if s.name == "new_chrom" else s)
with open(OUT / "events.tsv", "w") as fh:
    fh.write(f"# meioses={meioses}\n")
    ev.rename(columns={"new_chrom": "c", "new_pos": "p"}).assign(chrom=lambda d: d.c, start=lambda d: d.p,
        end=lambda d: d.p)[["chrom", "start", "end"]].to_csv(fh, sep="\t", index=False)

# 5. lift-bias check (inside vs outside the v2 call, on T2T coordinates; unplaced positions interpolated)
calls = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
calls = calls[(calls.species == SP) & (calls.version == "v2")].set_index("chromosome")
allp = co.copy(); allp["placed"] = allp.set_index(["chrom", "pos"]).index.isin(L.set_index(["chrom", "pos"]).index)
allp["t2t"] = np.nan
for c, g in allp.groupby("chrom"):
    lc = L[L.chrom == c].sort_values("pos")
    allp.loc[g.index, "t2t"] = np.interp(g.pos, lc.pos, lc.new_pos)
allp["inside"] = [calls.loc[c].peri_start <= p <= calls.loc[c].peri_end for c, p in zip(allp.chrom, allp.t2t)]
b = allp.groupby("inside").placed.agg(["size", "sum", "mean"]).rename(columns={"size": "crossovers", "sum": "placed",
                                                                                "mean": "placed_frac"})
b.index = b.index.map({True: "inside_v2_call", False: "outside_v2_call"})
b.to_csv(OUT / "lift_bias.tsv", sep="\t")
pc = allp.groupby(["chrom", "inside"]).placed.mean().unstack().rename(columns={True: "in", False: "out"})
pc.to_csv(OUT / "lift_bias_chrom.tsv", sep="\t")
print(b.to_string(), file=sys.stderr)
print(f"placed crossovers {len(ev)} / {len(co)} ({len(ev) / len(co):.1%}); share inside v2 call: "
      f"before lift (interpolated) {allp.inside.mean():.3%}, after lift {allp[allp.placed].inside.mean():.3%}",
      file=sys.stderr)
pin.unlink(); cmap.unlink()

# 6. how much of our assembly has a counterpart in IRGSP-1.0 at all (sequence absent from IRGSP cannot carry
#    crossovers in these data): lift a 20-kb grid of T2T-NIP positions back to IRGSP-1.0, placed share in/out of call
gin, gout = OUT / "grid_in.tsv", OUT / "grid_t2t_to_irgsp.tsv"
sz = pd.read_csv(str(NEW) + ".fai", sep="\t", header=None, usecols=[0, 1], names=["chrom", "len"], dtype={"chrom": str})
grid = pd.concat([pd.DataFrame({"chrom": c, "pos": np.arange(10000, n - 250, 20000)}) for c, n in
                  zip(sz.chrom, sz.len) if c in calls.index])
grid.to_csv(gin, sep="\t", index=False)
cmap.write_text("".join(f"{c}\t{c}\n" for c in map(str, range(1, 13))))
if not gout.exists():
    subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(NEW), "--new", str(OLD), "--in", str(gin),
                    "--out", str(gout), "--threads", "6", "--chrom-map", str(cmap)], check=True)
G = pd.read_csv(gout, sep="\t", dtype={"chrom": str})
grid["placed"] = grid.set_index(["chrom", "pos"]).index.isin(G.set_index(["chrom", "pos"]).index)
grid["inside"] = [calls.loc[c].peri_start <= p <= calls.loc[c].peri_end for c, p in zip(grid.chrom, grid.pos)]
gb = grid.groupby("inside").placed.mean().rename({True: "inside_v2_call", False: "outside_v2_call"})
print("T2T grid with an IRGSP-1.0 counterpart:", gb.round(3).to_dict(), file=sys.stderr)
grid.groupby(["chrom", "inside"]).placed.mean().unstack().rename(columns={True: "in", False: "out"}).to_csv(
    OUT / "grid_irgsp_cover_chrom.tsv", sep="\t")
gin.unlink(); cmap.unlink()
