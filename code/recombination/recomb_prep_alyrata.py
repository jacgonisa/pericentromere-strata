#!/usr/bin/env python3
"""A. lyrata crossovers on our MN47 long-read assembly (scratch/alyrata/genome.fa, scaffold_1..8) for the crossover
check of the pericentromere calls (2026-12-12). Dryad refuses scripted downloads: fetch the three files by hand.

Source: Hamala T, Mattila TM, Leinonen PH, Kuittinen H, Savolainen O (2017) Mol Ecol 26:3484, doi:10.1111/mec.14135;
Dryad doi:10.5061/dryad.q713h (CC0): Family1.csv, Family2.csv, QTL_script.r, saved in
scratch/recomb/refs/alyrata_hamala/. Two F2 families of Karhumaki (ssp. petraea) x Mayodan (ssp. lyrata), R/qtl CSV
(sep ";"): genotypes K / H / M ("-" missing) per ddRAD SNP; marker names c<chrom>p<Mb> give the position on A. lyrata
v1.0 (Hu et al. 2011, MN47, the accession of our assembly), row 2 the linkage group, row 3 the JoinMap cM.
As the authors' QTL_script.r, plants with <= 100 typed markers are left out.

Per family: each SNP is lifted v1.0 -> MN47 long-read with scripts/recomb_lift.py (+-250 bp, minimap2 -x sr,
MAPQ >= 30, >= 80% aligned) from anchors at offsets 0, +-1, 2, 5 kb (implied SNP position; anchors > 100 kb from the
median implied position dropped; the nearest anchor used). A SNP is kept if it lands on the scaffold that most SNPs of
its linkage group land on. Markers whose cM lies > 10 cM from the median of their 10 physical neighbours are dropped
(physical and JoinMap order agree, Spearman 0.98-1.0, but JoinMap jitters tight markers, so a strict order filter would
drop half of them). Genotypes are then read through an F2 hidden Markov model per plant and linkage group (states
K / H / M, Haldane transitions from the physical distance times the group's mean cM/bp, genotype error 0.10, Viterbi
path); markers that disagree with the path in > 15% of plants are dropped once and the path recomputed. A change of
path state between neighbouring markers is a crossover in that interval (K <-> M = two). F2 = 2 meioses per plant.
Raw genotype switches (singleton flips removed, as for potato) gave 13.4 crossovers per meiosis, twice the published
maps (698 and 700 cM, about 7 per meiosis): ddRAD genotype errors. The HMM gives 6.7.
Lift-bias check (lift_bias.tsv): per chromosome, SNPs inside / outside the call (v1 positions placed by interpolation
between kept markers) and the share placed and used.

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_alyrata.py
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_spans.py alyrata
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_profile.py alyrata
"""
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
PY = "/home/jg2070/miniforge3/bin/python3"
SP = "alyrata"
REF = R / "scratch/recomb/refs/alyrata_hamala"
W = R / "scratch/recomb/work_alyrata"; O = R / f"results/recombination/{SP}"
NEW = R / f"scratch/{SP}/genome.fa"; OLD = R / f"scratch/{SP}/ref_old.fa"      # Ensembl A. lyrata v.1.0, chromosomes 1-8
for d in (W, O):
    d.mkdir(parents=True, exist_ok=True)
OFFS = [0, 1000, -1000, 2000, -2000, 5000, -5000]
CODE = {"K": 0.0, "H": 1.0, "M": 2.0}


def sh(c):
    subprocess.run(c, shell=True, check=True)


EPS = 0.10          # genotype error per call (ddRAD F2), HMM emission; 0.10 gives 6.7 crossovers per meiosis against
                    # the published 7.0 (sweep 0.03-0.10, with or without a minimum segment support of 3-5 calls:
                    # 5.7-10.8 per meiosis, share inside the calls 0.43-0.48 throughout)
MAXDEV = 10.0       # cM: a marker is misplaced if its cM is this far from the median of its 10 physical neighbours
MAXDISC = 0.15      # markers whose calls disagree with the HMM path in more than this share of plants are dropped


def outliers(cm):
    """Markers in physical order whose cM is > MAXDEV from the median of up to 5 neighbours on each side."""
    cm = np.asarray(cm, float); bad = np.zeros(len(cm), bool)
    for i in range(len(cm)):
        nb = np.r_[cm[max(0, i - 5):i], cm[i + 1:i + 6]]
        bad[i] = len(nb) > 0 and abs(cm[i] - np.median(nb)) > MAXDEV
    return bad


def viterbi(G, pos, cm_per_bp):
    """F2 genotype HMM (states K=0, H=1, M=2) along markers in physical order; Haldane r from the physical distance
    times the linkage group's mean rate. G: markers x plants (nan = missing). Returns the path, markers x plants."""
    n, P = G.shape
    d = np.diff(pos) * cm_per_bp / 100.0
    r = 0.5 * (1 - np.exp(-2 * d)); s = 1 - r
    em = np.full((3, 3), EPS / 2); np.fill_diagonal(em, 1 - EPS); lem = np.log(em)
    out = np.zeros((n, P), int)
    for j in range(P):
        g = G[:, j]
        le = np.zeros((n, 3))
        ok = ~np.isnan(g); le[ok] = lem[:, g[ok].astype(int)].T
        V = np.log([0.25, 0.5, 0.25]) + le[0]; B = np.zeros((n, 3), int)
        for i in range(1, n):
            ri, si = r[i - 1], s[i - 1]
            T = np.array([[si * si, 2 * ri * si, ri * ri],
                          [ri * si, si * si + ri * ri, ri * si],
                          [ri * ri, 2 * ri * si, si * si]])
            M = V[:, None] + np.log(np.maximum(T, 1e-300))
            B[i] = M.argmax(0); V = M.max(0) + le[i]
        k = int(V.argmax()); out[-1, j] = k
        for i in range(n - 1, 0, -1):
            k = B[i, k]; out[i - 1, j] = k
    return out


def hmm_cos(G, pos, cm_per_bp):
    """Crossovers from the Viterbi path: (plant, start, end) per crossover, two for a K<->M step; and the
    per-marker share of plants whose call disagrees with the path."""
    path = viterbi(G, pos, cm_per_bp)
    ok = ~np.isnan(G); disc = ((path != np.nan_to_num(G, nan=-1)) & ok).sum(1) / np.maximum(ok.sum(1), 1)
    ev = []
    for j in range(G.shape[1]):
        for i in np.flatnonzero(path[1:, j] != path[:-1, j]):
            for _ in range(abs(int(path[i + 1, j]) - int(path[i, j]))):
                ev.append((j, pos[i], pos[i + 1]))
    return ev, disc


def read_family(f):
    rows = [l.rstrip("\n").split(";") for l in open(f)]
    names, lg, cm, plants = rows[0], rows[1], rows[2], rows[3:]
    m = pd.DataFrame({"id": names[7:], "lg": lg[7:], "cM": pd.to_numeric(cm[7:])})
    m["chrom"] = m.id.str.extract(r"^c(\d+)p")[0]
    m["pos"] = (m.id.str.extract(r"p([\d.]+)$")[0].astype(float) * 1e6).round().astype(int)
    ids = [p[0] for p in plants]
    G = pd.DataFrame([[CODE.get(x, np.nan) for x in p[7:]] for p in plants], index=ids).T   # markers x plants
    G.index = m.index
    return m, G


def main():
    summ, evs, used, before_all, nplants = [], [], [], [], 0
    for fam in ("Family1", "Family2"):
        m, G = read_family(REF / f"{fam}.csv")
        typed = G.notna().sum()
        G = G.loc[:, typed > 100]                            # QTL_script.r: ntyped > 100
        nplants += G.shape[1]
        summ += [(f"{fam}: SNPs", len(m)), (f"{fam}: F2 plants (> 100 typed markers)", G.shape[1]),
                 (f"{fam}: SNP linkage group = name chromosome", int((m.lg == m.chrom).sum()))]
        out = W / f"{fam}_lifted.tsv"
        if not out.exists():
            L = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
            a = [(r.chrom, r.pos + o, r.id, o) for r in m.itertuples() for o in OFFS if 1 <= r.pos + o <= L[r.chrom]]
            pd.DataFrame(a, columns=["chrom", "pos", "id", "offset"]).to_csv(W / f"{fam}_anchors.tsv", sep="\t",
                                                                             index=False)
            sh(f"{PY} {R}/scripts/recomb_lift.py --old {OLD} --new {NEW} --in {W}/{fam}_anchors.tsv --out {out} "
               f"--threads 8 2> {O}/lift_{fam}.log")
        l = pd.read_csv(out, sep="\t", dtype={"chrom": str, "new_chrom": str, "id": str})
        l["impl"] = np.where(l.strand == "+", l.new_pos - l.offset, l.new_pos + l.offset)
        l["med"] = l.groupby("id").impl.transform("median"); l = l[(l.impl - l.med).abs() <= 100_000].copy()
        l["aoff"] = l.offset.abs()
        b = l.sort_values(["id", "aoff"]).groupby("id").head(1).set_index("id")[["new_chrom", "impl", "strand", "aoff"]]
        m = m.join(b.rename(columns={"impl": "new_pos"}), on="id")
        major = m.dropna(subset=["new_chrom"]).groupby("lg").new_chrom.agg(lambda s: s.value_counts().index[0])
        m["target"] = m.lg.map(major)
        summ += [(f"{fam}: placed (anchors +-5 kb)", int(m.new_pos.notna().sum())),
                 (f"{fam}: linkage group -> scaffold", "; ".join(f"{k}->{v}" for k, v in major.items()))]
        # crossovers on v1.0, linkage order (all markers), for the lift-bias check
        rate = {c: g.cM.max() / (g.pos.max() - g.pos.min()) for c, g in m.groupby("lg")}   # cM per bp
        for c, g in m.groupby("lg", sort=False):
            g = g.sort_values("pos", kind="stable")
            for j, s, e in hmm_cos(G.loc[g.index].to_numpy(float), g.pos.to_numpy(), rate[c])[0]:
                before_all.append((major.get(c), fam, j, s, e))
        d = m[m.new_pos.notna() & (m.new_chrom == m.target)].copy(); d["new_pos"] = d.new_pos.astype(int)
        kept, n_order, n_disc, n = [], 0, 0, 0
        for c, g in d.groupby("target", sort=False):
            g = g.sort_values("new_pos"); bad = outliers(g.cM); n_order += int(bad.sum()); g = g[~bad]
            rt = rate[g.lg.iloc[0]]
            ev, disc = hmm_cos(G.loc[g.index].to_numpy(float), g.new_pos.to_numpy(), rt)
            if (disc > MAXDISC).any():                       # drop error-prone markers once and call again
                n_disc += int((disc > MAXDISC).sum()); g = g[disc <= MAXDISC]
                ev, disc = hmm_cos(G.loc[g.index].to_numpy(float), g.new_pos.to_numpy(), rt)
            kept.append(g)
            for j, s, e in ev:
                evs.append((c, s, e, fam, G.columns[j])); n += 1
        d = pd.concat(kept)
        summ += [(f"{fam}: dropped, unplaced or off the group's scaffold", len(m) - len(m[m.new_pos.notna() & (m.new_chrom == m.target)])),
                 (f"{fam}: dropped, cM > {MAXDEV:g} from its physical neighbours", n_order),
                 (f"{fam}: dropped, disagree with the HMM path in > {MAXDISC:.0%} of plants", n_disc),
                 (f"{fam}: SNPs used", len(d)), (f"{fam}: crossovers on our assembly", n),
                 (f"{fam}: crossovers per meiosis (published map: {m.groupby('lg').cM.max().sum() / 100:.2f})",
                  round(n / (2 * G.shape[1]), 2))]
        used.append(d.assign(family=fam))
    u = pd.concat(used)
    u[["family", "id", "lg", "cM", "chrom", "pos", "target", "new_pos", "strand", "aoff"]].rename(
        columns={"chrom": "v1_chrom", "pos": "v1_pos", "target": "chrom", "new_pos": "mn47_pos",
                 "aoff": "anchor_offset"}).to_csv(O / "markers_lifted.tsv", sep="\t", index=False)
    ev = pd.DataFrame(evs, columns=["chrom", "start", "end", "family", "plant"])
    meioses = 2 * nplants
    with open(O / "events.tsv", "w") as fh:
        fh.write(f"# meioses={meioses}\n"); ev[["chrom", "start", "end"]].to_csv(fh, sep="\t", index=False)
    ev.to_csv(O / "events_by_plant.tsv", sep="\t", index=False)
    summ += [("crossovers (events.tsv)", len(ev)), ("meioses (2 per F2)", meioses),
             ("crossovers per meiosis", round(len(ev) / meioses, 2))]
    pd.DataFrame(summ, columns=["item", "n"]).to_csv(O / "lift_summary.tsv", sep="\t", index=False)
    # ---- lift-bias check
    cl = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    cl = cl[(cl.species == SP) & (cl.version == "v2")]
    bf = pd.DataFrame(before_all, columns=["chrom", "family", "plant", "start", "end"])
    allm = pd.concat([read_family(REF / f"{f}.csv")[0].assign(family=f) for f in ("Family1", "Family2")])
    rows = []
    for r in cl.itertuples():
        c, ps, pe = r.chromosome, r.peri_start, r.peri_end
        ref = u[u.target == c].sort_values("pos")
        if len(ref) < 2:
            continue
        v1c = ref.chrom.mode()[0]
        a = allm[allm.chrom == v1c]
        est = np.interp(a.pos, ref.pos, ref.new_pos); ins = (est >= ps) & (est <= pe)
        k = set(zip(ref.family, ref.id)); kp = np.array([(f, i) in k for f, i in zip(a.family, a.id)])
        bb = bf[bf.chrom == c]; bm = np.interp((bb.start + bb.end) / 2, ref.pos, ref.new_pos); bin_ = (bm >= ps) & (bm <= pe)
        e = ev[ev.chrom == c]; em = (e.start + e.end) / 2; ein = (em >= ps) & (em <= pe)
        rows.append(dict(chrom=c, call_mb=round((pe - ps) / 1e6, 2), snps_in=int(ins.sum()), snps_out=int((~ins).sum()),
                         used_in=int((kp & ins).sum()), used_out=int((kp & ~ins).sum()),
                         co_v1_in=int(bin_.sum()), co_v1_out=int((~bin_).sum()),
                         co_mn47_in=int(ein.sum()), co_mn47_out=int((~ein).sum())))
    t = pd.DataFrame(rows); tot = t.drop(columns="chrom").sum(); tot["chrom"] = "all"
    t = pd.concat([t, tot.to_frame().T]).reset_index(drop=True)
    num = t.columns.drop("chrom"); t[num] = t[num].astype(float)
    t["used_rate_in"] = (t.used_in / t.snps_in).round(3); t["used_rate_out"] = (t.used_out / t.snps_out).round(3)
    t.to_csv(O / "lift_bias.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False)); print(t.to_string(index=False))


if __name__ == "__main__":
    main()
