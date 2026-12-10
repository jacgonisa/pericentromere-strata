#!/usr/bin/env python3
"""Brachypodium distachyon crossovers on our Bd21 T2T assembly (GCA_036872535.1, scratch/bdistachyon/genome.fa) for
the recombination check of the v2 pericentromere calls (Robin, via Jacob, 2026-12-10).

Source: Woods DP, Bednarek R, Bouche F, Gordon SP, Vogel JP, Garvin DF, Amasino RM (2017) Genetic architecture of
flowering-time variation in Brachypodium distachyon. Plant Physiol 173:269-279, doi:10.1104/pp.16.01178.
Data: Zenodo doi:10.5281/zenodo.61660, Supplemental_dataset_woods_2016.zip (886,022 bytes,
md5 1bc11e62963fcd0c52c80974db2924f1):
  Data/1_Genotype_Data_VF.csv              148 rows (lines) x 2,664 GBS SNP markers, calls Bd21 / Bd11 / HET / UNK
  Data/3_Table_genetic_and_physical_map.csv  1,694 markers kept in the published map (paper: 1,693) (5 LGs, 1,456.4 cM)
Population: Bd21 x Bd1-1 F7 recombinant inbred lines (single-seed descent). Marker names (Bd<chr>_<pos>) give the
position on the Bd21 v2.0 assembly (the supplement's gene table is 'V2.1'; its gene coordinates match NCBI
GCA_000005505.2 exactly, e.g. Bradi1g59460 58,768,424-58,776,717). The positions in the names are rounded to the
kb (all end in 000), so each marker is placed to within +-1 kb.

Route:
  1. download the Zenodo zip and Bd21 v2.0 (NCBI GCA_000005505.2_Brachypodium_distachyon_v2.0_genomic.fna.gz,
     86,497,441 bytes, md5 d50bef21671a81db432cda1c263a70e0); keep chromosomes CM000880.2-CM000884.2 as Bd1-Bd5.
  2. markers: the 1,694 markers of the published map (the authors' marker QC); lift each marker position
     v2 -> T2T with scripts/recomb_lift.py (+-250 bp, MAPQ >= 30, same chromosome, Bd<n> -> <n>). Markers whose
     T2T position is out of order relative to v2 (not in the longest monotone run) are dropped (counted).
  3. lines, with the authors' line filters (Final_script.R): drop lines with > 30% missing calls over the map
     markers, lines with > 90% or < 10% of either parental genotype, and one of each pair of lines with > 90%
     identical calls. Rows with a duplicated ID (3 IDs) are all dropped (the authors kept the first copy). No marker
     missing-data filter: the 1,694 map markers already passed the authors' marker QC (their 85%-typed rule would
     keep only 1,017 of them here, because it was applied before their own line filters), and missing calls only
     widen crossover intervals.
  4. per line and chromosome, along T2T order: HET and UNK are missing; a call that differs from both flanking
     calls, which agree with each other, is a singleton flip and is set missing; every remaining switch Bd21 <-> Bd11
     between consecutive calls is one crossover, the interval between the two markers (T2T coordinates).
  5. meioses: a selfed RIL carries ~2x the breakpoints of one meiosis (Haldane & Waddington R = 2r/(1+2r)), so we
     count 2 meioses per RIL ("# meioses=2N"; densities are then in per-meiosis cM/Mb, comparable with the 1,456 cM
     published map, which R/qtl estimated with crosstype "riself").
  6. lift-bias check: unplaced markers get a T2T coordinate by interpolation between placed neighbours; placement
     rate and marker density inside vs outside the v2 call, before and after lifting. Plus a 20-kb grid of T2T
     positions lifted back to v2.0: the share of the call that has a v2 counterpart at all (sequence missing from v2
     cannot carry markers, which would fake suppression).

  usage: python3 scripts/recomb_prep_bdistachyon.py      (from the repo root; ~2 min with 6 threads)
"""
import hashlib, subprocess, sys, urllib.request, zipfile, gzip
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
SP = "bdistachyon"
OUT = R / "results/recombination" / SP
REF = R / "scratch/recomb/refs"
NEW = R / "scratch/bdistachyon/genome.fa"
PY = "/home/jg2070/miniforge3/bin/python3"
ZURL, ZMD5 = ("https://zenodo.org/api/records/61660/files/Supplemental_dataset_woods_2016.zip/content",
              "1bc11e62963fcd0c52c80974db2924f1")
V2 = "GCA_000005505.2_Brachypodium_distachyon_v2.0"
VURL = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/005/505/{V2}/{V2}_genomic.fna.gz"
VMD5 = "d50bef21671a81db432cda1c263a70e0"
OUT.mkdir(parents=True, exist_ok=True)
DZ, DV = REF / "bdistachyon_woods", REF / "bd21_v2"
DZ.mkdir(parents=True, exist_ok=True); DV.mkdir(parents=True, exist_ok=True)
log = lambda *a: print(*a, file=sys.stderr)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# 1. downloads
z = DZ / "Supplemental_dataset_woods_2016.zip"
if not z.exists():
    urllib.request.urlretrieve(ZURL, z)
assert md5(z) == ZMD5, "zenodo zip md5 mismatch"
with zipfile.ZipFile(z) as zf:
    geno = pd.read_csv(zf.open("Data/1_Genotype_Data_VF.csv"))
    gmap = pd.read_csv(zf.open("Data/3_Table_genetic_and_physical_map.csv"), sep="\t")
OLD = DV / "bd21_v2.0.fa"
if not OLD.exists():
    gz = DV / f"{V2}_genomic.fna.gz"
    if not gz.exists():
        urllib.request.urlretrieve(VURL, gz)
    assert md5(gz) == VMD5, "v2 fasta md5 mismatch"
    ren = {f"CM00088{i}.2": f"Bd{i + 1}" for i in range(5)}
    with gzip.open(gz, "rt") as fi, open(OLD, "w") as fo:
        keep = False
        for l in fi:
            if l.startswith(">"):
                acc = l[1:].split()[0]; keep = acc in ren
                if keep:
                    fo.write(f">{ren[acc]}\n")
            elif keep:
                fo.write(l)
    subprocess.run(["/home/jg2070/miniforge3/envs/teltrack/bin/samtools", "faidx", str(OLD)], check=True)
    gz.unlink()
fai = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
assert fai["Bd1"] == 75119905 and fai["Bd5"] == 28563423, "old assembly is not Bd21 v2.0"

# 2. markers of the published map, lifted
gmap = gmap.rename(columns={"ScaffoldID": "chrom", "ScaffoldPosition": "pos", "GeneticPosition": "cM"})
gmap = gmap[["Marker_name", "chrom", "pos", "cM"]].copy()
assert (gmap.pos <= gmap.chrom.map(fai)).all()
pin, pout, cmap = OUT / "lift_in.tsv", OUT / "lift_out.tsv", OUT / "chrom_map.tsv"
gmap[["chrom", "pos", "Marker_name"]].to_csv(pin, sep="\t", index=False)
cmap.write_text("".join(f"Bd{i}\t{i}\n" for i in range(1, 6)))
if not pout.exists():
    subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(OLD), "--new", str(NEW), "--in", str(pin),
                    "--out", str(pout), "--threads", "6", "--chrom-map", str(cmap)], check=True)
L = pd.read_csv(pout, sep="\t", dtype={"new_chrom": str})


def lis_keep(x):
    """Indices (into x) of the longest strictly increasing subsequence."""
    import bisect
    tails, tidx, prev = [], [], [-1] * len(x)
    for i, v in enumerate(x):
        k = bisect.bisect_left(tails, v)
        if k == len(tails):
            tails.append(v); tidx.append(i)
        else:
            tails[k] = v; tidx[k] = i
        prev[i] = tidx[k - 1] if k else -1
    out, i = [], tidx[-1] if tidx else -1
    while i >= 0:
        out.append(i); i = prev[i]
    return out[::-1]


keep_rows = []
for c, g in L.groupby("chrom"):
    g = g.sort_values("pos")
    y = g.new_pos.to_numpy()
    up, dn = lis_keep(list(y)), lis_keep(list(-y))
    best = up if len(up) >= len(dn) else dn
    keep_rows.append(g.iloc[best])
Lk = pd.concat(keep_rows)
n_order = len(L) - len(Lk)
log(f"markers in map {len(gmap)}; lifted {len(L)} ({len(L) / len(gmap):.1%}); dropped out of order {n_order}; "
    f"used {len(Lk)}")

# 3. genotype matrix, authors' filters
geno = geno[~geno.ID.duplicated(keep=False)].set_index("ID")
geno.columns = [c.replace(".", "_") for c in geno.columns]
n_lines0 = len(geno)
G = geno[Lk.Marker_name].replace({"UNK": np.nan, "HET": np.nan})
miss = G.isna().mean(1); G = G[miss <= 0.30]
p11 = (G == "Bd11").sum(1) / G.notna().sum(1)
G = G[(p11 <= 0.9) & (p11 >= 0.1)]
A = G.to_numpy(); ids = list(G.index); drop = set()
for i in range(len(ids)):
    for j in range(i + 1, len(ids)):
        if ids[i] in drop or ids[j] in drop:
            continue
        m = pd.notna(A[i]) & pd.notna(A[j])
        if m.sum() and (A[i][m] == A[j][m]).mean() > 0.9:
            drop.add(ids[j])
G = G.drop(index=list(drop))
log(f"lines {n_lines0} (after dropping duplicated IDs) -> {len(G)} kept (near-identical dropped {len(drop)}); "
    f"markers {G.shape[1]}")

# 4. crossovers per line
pos = Lk.set_index("Marker_name").loc[G.columns]
ev, nsing = [], 0
for c, mk in pos.groupby("new_chrom"):
    mk = mk.sort_values("new_pos")
    P = mk.new_pos.to_numpy()
    for line, row in G[mk.index].iterrows():
        v = row.to_numpy(); ok = np.where(pd.notna(v))[0]
        calls = list(v[ok]); idx = list(ok)
        changed = True
        while changed:                      # remove singleton flips (A B A -> A . A), repeat until stable
            changed = False
            for k in range(1, len(calls) - 1):
                if calls[k] != calls[k - 1] and calls[k - 1] == calls[k + 1]:
                    del calls[k]; del idx[k]; nsing += 1; changed = True; break
        for k in range(1, len(calls)):
            if calls[k] != calls[k - 1]:
                ev.append((c, int(P[idx[k - 1]]), int(P[idx[k]]), line))
ev = pd.DataFrame(ev, columns=["chrom", "start", "end", "line"])
N = len(G); meioses = 2 * N
log(f"singleton flips removed {nsing}; crossovers {len(ev)} in {N} RILs ({len(ev) / N:.1f} per RIL); "
    f"map length implied {len(ev) / meioses * 100:.0f} cM (published 1,456 cM)")
ev = ev.sort_values(["chrom", "start"], key=lambda s: s.astype(int) if s.name == "chrom" else s)
with open(OUT / "events.tsv", "w") as fh:
    fh.write(f"# meioses={meioses}\n")
    ev[["chrom", "start", "end"]].to_csv(fh, sep="\t", index=False)
ev.to_csv(OUT / "events_by_line.tsv", sep="\t", index=False)
Lk.to_csv(OUT / "markers_lifted.tsv", sep="\t", index=False)

# 5. lift-bias check
calls = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
calls = calls[(calls.species == SP) & (calls.version == "v2")].set_index("chromosome")
allm = gmap.copy(); allm["new_chrom"] = allm.chrom.str[2:]
allm["placed"] = allm.Marker_name.isin(Lk.Marker_name)
allm["t2t"] = np.nan
for c, g in allm.groupby("chrom"):
    lc = Lk[Lk.chrom == c].sort_values("pos")
    allm.loc[g.index, "t2t"] = np.interp(g.pos, lc.pos, lc.new_pos)
allm.loc[allm.placed, "t2t"] = allm.loc[allm.placed, "Marker_name"].map(Lk.set_index("Marker_name").new_pos)
allm["inside"] = [calls.loc[c].peri_start <= p <= calls.loc[c].peri_end for c, p in zip(allm.new_chrom, allm.t2t)]
call_mb = ((calls.peri_end - calls.peri_start) / 1e6).sum(); tot_mb = (calls["size"] / 1e6).sum()
b = allm.groupby("inside").placed.agg(["size", "sum", "mean"]).rename(
    columns={"size": "markers", "sum": "placed_used", "mean": "placed_frac"})
b.index = b.index.map({True: "inside_v2_call", False: "outside_v2_call"})
b["mb"] = [call_mb if i == "inside_v2_call" else tot_mb - call_mb for i in b.index]
b["markers_per_mb_before"] = (b.markers / b.mb).round(2); b["markers_per_mb_after"] = (b.placed_used / b.mb).round(2)
b.to_csv(OUT / "lift_bias.tsv", sep="\t")
allm.groupby(["new_chrom", "inside"]).placed.agg(["size", "mean"]).to_csv(OUT / "lift_bias_chrom.tsv", sep="\t")
log(b.to_string())
gin, gout = OUT / "grid_in.tsv", OUT / "grid_t2t_to_v2.tsv"
sz = pd.read_csv(str(NEW) + ".fai", sep="\t", header=None, usecols=[0, 1], names=["chrom", "len"], dtype={"chrom": str})
grid = pd.concat([pd.DataFrame({"chrom": c, "pos": np.arange(10000, n - 250, 20000)}) for c, n in
                  zip(sz.chrom, sz.len) if c in calls.index])
grid.to_csv(gin, sep="\t", index=False)
cmap.write_text("".join(f"{i}\tBd{i}\n" for i in range(1, 6)))
if not gout.exists():
    subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(NEW), "--new", str(OLD), "--in", str(gin),
                    "--out", str(gout), "--threads", "6", "--chrom-map", str(cmap)], check=True)
Gd = pd.read_csv(gout, sep="\t", dtype={"chrom": str})
grid["placed"] = grid.set_index(["chrom", "pos"]).index.isin(Gd.set_index(["chrom", "pos"]).index)
grid["inside"] = [calls.loc[c].peri_start <= p <= calls.loc[c].peri_end for c, p in zip(grid.chrom, grid.pos)]
grid.groupby(["chrom", "inside"]).placed.mean().unstack().rename(columns={True: "in", False: "out"}).to_csv(
    OUT / "grid_v2_cover_chrom.tsv", sep="\t")
log("T2T grid with a v2.0 counterpart:",
    grid.groupby("inside").placed.mean().rename({True: "inside_v2_call", False: "outside_v2_call"}).round(3).to_dict())
for p in (pin, cmap, gin):
    p.unlink()
