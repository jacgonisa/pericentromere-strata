#!/usr/bin/env python3
"""Bread wheat crossovers on our Chinese Spring assembly (CS-IAAS v1.1, GCA_040256815.2) for the recombination
check of the v2 pericentromere calls (Robin, via Jacob, 2026-12-10).

Source: Chinese Spring x Renan (CsRe) mapping population genotyped with the TaBW280K Axiom array.
Zenodo doi:10.5281/zenodo.4486612, "Genotyping of the Chinese Spring x Renan mapping population with the TaBW280K
SNP array" (csre_genotyping.zip, 2,470,795 bytes, md5 76b74fa8ef6fa340a8da1c9c051d6694; Kitt J, Darrier B,
Rimbert H, Sourdille P, Paux E; array: Rimbert et al. 2018 PLoS ONE; population: Choulet et al. 2014 Science).
csre_genotyping.txt: 79,564 SNPs (chr, region, SNP, posSNP on IWGSC RefSeq v1.0) x 406 lines, genotypes A/B/-
(no heterozygous calls). Zenodo describes the lines as Single Seed Descent (SSD) individuals, i.e. RILs: we count
2 meioses per line (a selfed RIL carries ~2x the single-meiosis map), # meioses = 2 x 406 = 812.

Old assembly: IWGSC RefSeq v1.0 (GCA_900519105.1), Ensembl Plants current
fasta/triticum_aestivum/dna/Triticum_aestivum.IWGSC.dna.chromosome.{1A..7D}.fa.gz (BSD `sum` checked against
CHECKSUMS; ~14 GB unpacked) -> scratch/recomb/refs/refseqv1/refseqv1.fa; deleted after lifting.

Steps
 1. Marker QC on RefSeq v1.0 order: drop markers with > 20% missing calls; drop markers whose genotype vector
    disagrees with BOTH physical neighbours (previous and next kept marker) in > 15% of lines (misplaced markers
    produce a double crossover in many lines).
 2. Lift every QC marker RefSeq v1.0 -> CS-IAAS v1.1 with scripts/recomb_lift.py (+-250 bp, MAPQ >= 30), one
    chromosome at a time: the target is that chromosome of our assembly only (homeologue-aware MAPQ is lost, but
    the marker was genetically mapped to that chromosome; and the whole 14.5-Gb target would exceed minimap2's
    default 8-Gb index batch (-I), which gives per-part MAPQs). Lifted markers are then ordered by OUR coordinates
    (CS-IAAS corrects misoriented RefSeq v1.0 scaffolds, so the old order is not imposed) and markers out of
    physical order on our assembly - genotypes discordant with both new neighbours in > 15% of lines - are dropped
    iteratively (worst of each flagged run first).
 3. Crossovers per line and chromosome on the lifted markers in OUR physical order: missing calls skipped; singleton
    genotype flips (one marker differing from identical genotypes on both sides) set to missing; each remaining
    switch of parental genotype = one crossover, interval between the two flanking informative markers (lifted
    positions, 1-based closed).
 4. Lift-bias check: the same calling on all QC markers in RefSeq v1.0 coordinates, interval ends carried to our
    assembly by interpolation between lifted markers; share of crossovers inside the v2 call compared, and the
    marker placement rate inside vs outside the call.
 5. Independent processing check: CsRe meiotic map in 4-Mb windows (Danguy des Deserts et al. 2021 GBE, Zenodo
    doi:10.5281/zenodo.4486586, S12) vs our crossover density over the same windows carried to our assembly.

  usage: python3 scripts/recomb_prep_taestivum.py        (repo root; RefSeq v1.0 must be in scratch/recomb/refs/refseqv1)
"""
import hashlib, subprocess, sys, urllib.request, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
SP = "taestivum"
OUT = R / "results/recombination" / SP
REF = R / "scratch/recomb/refs/csre"
OLD = R / "scratch/recomb/refs/refseqv1/refseqv1.fa"
NEW = R / "scratch/taestivum/genome.fa"
PY, BIN = "/home/jg2070/miniforge3/bin/python3", "/home/jg2070/miniforge3/envs/teltrack/bin"
URL = "https://zenodo.org/api/records/4486612/files/csre_genotyping.zip/content"
MD5 = "76b74fa8ef6fa340a8da1c9c051d6694"
OUT.mkdir(parents=True, exist_ok=True); REF.mkdir(parents=True, exist_ok=True)
CHROMS = [f"{i}{g}" for i in range(1, 8) for g in "ABD"]

# 0. download + read
z = REF / "csre_genotyping.zip"
if not z.exists():
    urllib.request.urlretrieve(URL, z)
assert hashlib.md5(z.read_bytes()).hexdigest() == MD5, "md5 mismatch"
with zipfile.ZipFile(z) as zf:
    g = pd.read_csv(zf.open("csre_genotyping.txt"), sep="\t", dtype={"chr": str})
lines = list(g.columns[5:])
M = g[lines].apply(lambda col: col.map({"A": 0.0, "B": 1.0})).to_numpy(float)
g = g[["chr", "region", "SNP", "posSNP"]].rename(columns={"chr": "chrom", "posSNP": "pos"})
print(f"markers {len(g)}, lines {len(lines)}", file=sys.stderr)

def disc(a, b):
    """Per-row share of lines with different genotypes (missing calls ignored)."""
    ok = ~np.isnan(a) & ~np.isnan(b)
    return ((a != b) & ok).sum(1) / np.maximum(ok.sum(1), 1)


# 1. marker QC on the old order
miss = np.isnan(M).mean(1)
keep = miss <= 0.2
qc = np.zeros(len(g), bool)
for c in CHROMS:
    idx = np.where((g.chrom == c).to_numpy() & keep)[0]
    idx = idx[np.argsort(g.pos.to_numpy()[idx], kind="stable")]
    X = M[idx]

    dp = np.r_[0, disc(X[1:], X[:-1])]; dn = np.r_[disc(X[:-1], X[1:]), 0]
    qc[idx[~((dp > 0.15) & (dn > 0.15))]] = True
print(f"QC: missing>20% {int((~keep).sum())}; discordant with both neighbours {int(keep.sum() - qc.sum())}; "
      f"kept {int(qc.sum())}", file=sys.stderr)
g["qc"] = qc

# 2. lift, per chromosome
pout = OUT / "markers_lifted.tsv"
if not pout.exists():
    parts = []
    for c in CHROMS:
        tdir = OUT / "tmp"; tdir.mkdir(exist_ok=True)
        tfa, pin, po = tdir / f"{c}.fa", tdir / "in.tsv", tdir / "out.tsv"
        subprocess.run(f"{BIN}/samtools faidx {NEW} {c} > {tfa}", shell=True, check=True)
        g.loc[g.qc & (g.chrom == c), ["chrom", "pos", "SNP"]].to_csv(pin, sep="\t", index=False)
        subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(OLD), "--new", str(tfa), "--in", str(pin),
                        "--out", str(po), "--threads", "6"], check=True)
        parts.append(pd.read_csv(po, sep="\t", dtype={"chrom": str, "new_chrom": str}))
        for p in (tfa, pin, po):
            p.unlink()
    pd.concat(parts).to_csv(pout, sep="\t", index=False)
L = pd.read_csv(pout, sep="\t", dtype={"chrom": str, "new_chrom": str})
L = L[L.new_chrom == L.chrom]


# Markers are put in OUR physical order (CS-IAAS v1.1 corrects RefSeq v1.0 misoriented / misplaced scaffolds, so the
# old order is not used). A marker out of physical order on our assembly (wrong lift, or a genuine genetic/physical
# conflict) differs from both its new neighbours in many lines: drop markers discordant with both neighbours in
# > 15% of lines, worst first, until none is left. For information we also count markers outside the longest
# increasing run of new positions along the old order (i.e. moved relative to RefSeq v1.0).
import bisect


def lis_len(v):
    t = []
    for x in v:
        j = bisect.bisect_left(t, x)
        t[j:j + 1] = [x]
    return len(t)


row = {k: i for i, k in enumerate(g.SNP)}
good, n_disc, n_moved = [], 0, 0
for c, d in L.groupby("chrom"):
    n_moved += len(d) - lis_len(d.sort_values("pos").new_pos.to_numpy())
    d = d.sort_values("new_pos")
    while True:
        X = M[[row[s] for s in d.SNP]]
        dp = np.r_[0, disc(X[1:], X[:-1])]; dn = np.r_[disc(X[:-1], X[1:]), 0]
        bad = np.minimum(dp, dn)
        if bad.max() <= 0.15:
            break
        # drop the worst marker of each run of flagged markers, then re-test
        fl = bad > 0.15; worst = []
        i = 0
        while i < len(fl):
            if fl[i]:
                j = i
                while j + 1 < len(fl) and fl[j + 1]:
                    j += 1
                worst.append(i + int(np.argmax(bad[i:j + 1]))); i = j + 1
            else:
                i += 1
        n_disc += len(worst); d = d.drop(d.index[worst])
    good.append(d)
L = pd.concat(good)
print(f"lifted on the same chromosome {len(L) + n_disc}; moved relative to RefSeq v1.0 order {n_moved}; "
      f"discordant with both neighbours in our order, dropped {n_disc}; used {len(L)}", file=sys.stderr)


def call(order_idx, pos):
    """Crossovers for markers order_idx (rows of M, in physical order) with positions pos; returns (line, s, e)."""
    X = M[order_idx]; out = []
    for j in range(X.shape[1]):
        v = X[:, j]; ii = np.where(~np.isnan(v))[0]; gv = v[ii]
        if len(gv) < 3:
            continue
        flip = np.r_[False, (gv[1:-1] != gv[:-2]) & (gv[:-2] == gv[2:]), False]
        ii, gv = ii[~flip], gv[~flip]
        sw = np.where(gv[1:] != gv[:-1])[0]
        out += [(j, pos[ii[k]], pos[ii[k + 1]]) for k in sw]
    return out


calls = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
calls = calls[(calls.species == SP) & (calls.version == "v2")].set_index("chromosome")
row = {k: i for i, k in enumerate(g.SNP)}
ev, evo, bias = [], [], []
for c in CHROMS:
    d = L[L.chrom == c].sort_values("new_pos")
    co = call(np.array([row[s] for s in d.SNP]), d.new_pos.to_numpy())
    ev += [(c, s, e, lines[j]) for j, s, e in co]
    # same calling on all QC markers in old coordinates, carried over by interpolation
    o = g[g.qc & (g.chrom == c)].sort_values("pos")
    ds = d.sort_values("pos")
    f = lambda x: np.interp(x, ds.pos, ds.new_pos)
    co_o = call(o.index.to_numpy(), o.pos.to_numpy())
    evo += [(c, f(s), f(e)) for j, s, e in co_o]
    ps, pe = calls.loc[c].peri_start, calls.loc[c].peri_end
    t = f(o.pos.to_numpy()); placed = o.SNP.isin(d.SNP).to_numpy(); ins = (t >= ps) & (t <= pe)
    bias.append(dict(chrom=c, markers_in=int(ins.sum()), placed_in=round(placed[ins].mean(), 3),
                     markers_out=int((~ins).sum()), placed_out=round(placed[~ins].mean(), 3)))
ev = pd.DataFrame(ev, columns=["chrom", "start", "end", "line"])
with open(OUT / "events.tsv", "w") as fh:
    fh.write(f"# meioses={2 * len(lines)}\n")
    ev[["chrom", "start", "end"]].to_csv(fh, sep="\t", index=False)
B = pd.DataFrame(bias); B.to_csv(OUT / "lift_bias_chrom.tsv", sep="\t", index=False)


def share_in(df):
    mid = (df.start + df.end) / 2
    return np.mean([calls.loc[c].peri_start <= m <= calls.loc[c].peri_end for c, m in zip(df.chrom, mid)])


evo = pd.DataFrame(evo, columns=["chrom", "start", "end"])
tot = B[["markers_in", "markers_out"]].sum()
pin_ = (B.placed_in * B.markers_in).sum() / tot.markers_in; pout_ = (B.placed_out * B.markers_out).sum() / tot.markers_out
pd.DataFrame([dict(markers_qc=int(g.qc.sum()), markers_used=len(L), placed_frac_inside_call=round(pin_, 3),
                   placed_frac_outside_call=round(pout_, 3), co_before_lift=len(evo), co_after_lift=len(ev),
                   share_in_call_before=round(share_in(evo), 4), share_in_call_after=round(share_in(ev), 4),
                   co_per_line=round(len(ev) / len(lines), 1),
                   median_interval_kb=round(float((ev.end - ev.start).median() / 1e3), 1))]
             ).T.to_csv(OUT / "lift_bias.tsv", sep="\t", header=False)
print(open(OUT / "lift_bias.tsv").read(), file=sys.stderr)

# 5. second check (README only): CsRe meiotic map in 4-Mb windows on RefSeq v1.0 from Danguy des Deserts et al.
#    2021 GBE 13:evab152 (Zenodo doi:10.5281/zenodo.4486586, supplementary_file_S12_historical_and_meiotic_maps_4Mb.txt,
#    md5 1b4b588c2bbd27af470d358111076cfb). Window edges carried to our assembly by interpolation between lifted
#    markers; our crossover density over the same intervals; Spearman correlation and in/out-of-call ratios.
S12 = R / "scratch/recomb/refs/danguy/S12.txt"
if not S12.exists():
    S12.parent.mkdir(parents=True, exist_ok=True)
    urllib.request.urlretrieve("https://zenodo.org/api/records/4486586/files/"
                               "supplementary_file_S12_historical_and_meiotic_maps_4Mb.txt/content", S12)
assert hashlib.md5(S12.read_bytes()).hexdigest() == "1b4b588c2bbd27af470d358111076cfb"
s = pd.read_csv(S12, sep="\t", dtype={"chr": str})
s = s[s.population == "CsRe"].copy()
res = []
for c, d in s.groupby("chr"):
    lc = L[L.chrom == c].sort_values("pos")
    lo, hi = lc.pos.min(), lc.pos.max()
    d = d[(d.posl >= lo) & (d.posr <= hi)].copy()            # only windows inside the lifted marker span
    d["ns"] = np.interp(d.posl, lc.pos, lc.new_pos); d["nend"] = np.interp(d.posr, lc.pos, lc.new_pos)
    e = ev[ev.chrom == c]; mid = ((e.start + e.end) / 2).to_numpy()
    d["ours"] = [((mid >= a) & (mid < b)).sum() / (2 * len(lines)) * 100 / max((b - a) / 1e6, 1e-9)
                 for a, b in zip(d.ns, d.nend)]
    m = (d.ns + d.nend) / 2
    d["inside"] = (m >= calls.loc[c].peri_start) & (m <= calls.loc[c].peri_end)
    res.append(d)
s = pd.concat(res)
s[["chr", "posl", "posr", "rec_rate", "ns", "nend", "ours", "inside"]].to_csv(OUT / "danguy_S12_compare.tsv", sep="\t",
                                                                            index=False)
rho = s[["rec_rate", "ours"]].corr("spearman").iloc[0, 1]
r_in = s.groupby("inside")[["rec_rate", "ours"]].mean()
print(f"Danguy S12 CsRe: {len(s)} windows; Spearman(S12, ours) = {rho:.3f}; mean cM/Mb inside/outside call: "
      f"S12 {r_in.rec_rate[True]:.3f}/{r_in.rec_rate[False]:.3f}, ours {r_in.ours[True]:.3f}/{r_in.ours[False]:.3f}",
      file=sys.stderr)

# 6. IWGSC recombination-based regions (R1 | R2a ... R2b | R3, labels in the genotype table) vs the call edges:
#    boundary = midpoint between the 99th percentile of R1 (R2b) and the 1st percentile of R2a (R3) lifted positions
with zipfile.ZipFile(z) as zf:
    reg = pd.read_csv(zf.open("csre_genotyping.txt"), sep="\t", usecols=["SNP", "region"])
LR = L.merge(reg, on="SNP"); rr = []
for c, d in LR.groupby("chrom"):
    q = lambda r, p: d[d.region == r].new_pos.quantile(p) / 1e6
    b1, b2 = (q("R1", .99) + q("R2a", .01)) / 2, (q("R2b", .99) + q("R3", .01)) / 2
    cs, ce = calls.loc[c].peri_start / 1e6, calls.loc[c].peri_end / 1e6
    rr.append(dict(chrom=c, R1_R2a=round(b1, 1), call_start=round(cs, 2), R2b_R3=round(b2, 1), call_end=round(ce, 2),
                   dL=round(cs - b1, 1), dR=round(ce - b2, 1)))
rr = pd.DataFrame(rr); rr.to_csv(OUT / "iwgsc_regions_vs_call.tsv", sep="\t", index=False)
print(f"IWGSC region boundaries vs call edges: median |diff| left {rr.dL.abs().median()} Mb, right "
      f"{rr.dR.abs().median()} Mb", file=sys.stderr)
