#!/usr/bin/env python3
"""Stage 2 of the jujube crossover re-calling: phase each parent's markers from co-segregation in the F1, infer the
parental haplotype each F1 inherited along each chromosome with a two-state HMM, and call crossovers of the female
(JMS2, FJMS) and male (Jiaocheng 5, MJ5) meioses on Dongzao T2T (GCF_031755915.1).

Source: Yan F et al. 2022 Front Plant Sci 13:1001850, doi:10.3389/fpls.2022.1001850; reads ENA PRJNA877294
(140 F1, ~2.6x mapped each). Inputs from stages 0/1: scratch/recomb/zjujuba/markers.tsv.gz (classes F = female het /
male hom, M = male het / female hom, AB = both hom different) and counts/<run>.tsv.gz (allele depths per F1).

Method (per parent P in {F, M}, per chromosome; markers of class P only):
 1. Evidence per F1 k and marker i: n_x, n_y reads of the allele shared with the other parent (x) and of P's
    specific allele (y). L_ik = log P(reads | F1 inherited P's y-homolog) - log P(reads | x-homolog)
       = (n_x + n_y) log 0.5 - n_x log(1 - e) - n_y log e,  e = 0.01, clipped to [-CAP, CAP] (CAP = 3).
    One y read is strong evidence (+3); x-only reads are weak (-0.69 each).
 2. Phasing (which homolog of P carries y): markers in physical order; pass 1 is greedy: the F1 states of the last
    K accepted markers, S_k = sum phi_i L_ik, vote on the next marker j: c_j = sum_k tanh(S_k/2) tanh(L_jk/2) /
    sum_k |...|; phi_j = sign(c_j), accepted if |c_j| >= CMIN and >= NMIN F1s have a y read at j. Passes 2-3
    re-phase every marker from the K accepted markers on BOTH sides (excluding itself), which removes
    start-up and order effects. A marker whose y allele is not linked to its neighbours (paralog, misclassified
    hk x hk, error) has |c_j| small and is dropped.
 3. Re-phasing (twice): HMM per F1 with conservative cleaning (every internal segment < MINSPAN removed), then
    every marker is re-phased from those F1 haplotypes, c_j = sum_k h_kj tanh(L_jk/2) / sum_k |...|, kept if
    |c_j| >= CMIN (this corrects small misphased clusters that would otherwise appear as short double switches
    in many F1, and drops paralogs / misclassified hk x hk sites whose y allele does not follow the haplotypes).
 4. HMM per F1: states = P's homolog 1 / 2, emissions +-phi_i L_ik / 2, switch probability between consecutive
    markers 1 - exp(-d * RHO), RHO = 4.6e-8 per bp (~18 crossovers per meiosis on 393 Mb, the paper's ~1,800-cM
    sex maps). Viterbi path; then every internal segment shorter than MINSPAN (2 Mb) is merged into its flanks:
    double crossovers < 2 Mb (~10 cM) apart on one chromatid are implausible with interference, and on the
    first real F1s such segments were artefacts: dense blocks of opposite-homolog reads 0.1-0.3 Mb long recurring
    at the same place in several F1 (mismapping / structural differences) and 1-2 Mb double switches in a region
    whose order probably differs between the male's homologs and the reference. Chromosome-end segments shorter
    than MINSPAN/2 are merged only if weakly supported: summed evidence < MINSUP (12) or strong evidence from
    < MINLOCI (5) distinct 2-kb bins (one read pair or one gene-conversion tract carries several adjacent SNPs).
 5. Crossover = state switch; interval = from the last marker with a y read supporting the old state to the first
    with a y read supporting the new state (evidence > 1.5: a y read, or >= 3 x-only reads).
 6. QC per F1 (before phasing; F1s failing it are excluded from phasing): AB markers (every true F1 is het): male-allele read fraction (expect 0.5; ~0 = self of the female or
    a seed from another mother, intermediate = contamination); F and M markers: y-read fraction (expect ~0.25, flagged < 0.08;
    ~0 for the male class = not fathered by Jiaocheng 5); crossover counts per parent (|robust z| > 4 flagged).
    Flagged F1s are dropped from events.tsv (both meioses); meioses = 2 x F1s kept.
 7. Linkage breaks: a 1-Mb window holding > 0.3 switches per F1 (each switch spread over its interval, as in
    recomb_profile.py; > 30 cM/Mb, implausible for crossovers) means the
    two sides are not linked as assembled in that parent (heterozygous translocation / inversion, misassembly) or a
    phasing junction error; the switches there are dropped and the window is reported (linkage_breaks.tsv).
    Also logged: the largest number of F1 switching at one marker interval (> 20% = "PHASE ERROR?").

Simulation (--simulate N): the same pipeline on simulated F1s at the real marker positions with the real read
depth distribution, known random phases, Poisson(1.5) crossovers per chromosome per meiosis (none closer than 5 Mb), read error 0.5% and
3% bad markers (y present in half the F1s irrespective of haplotype): reports sensitivity, false positives and
breakpoint accuracy.

usage: python3 recomb_prep_zjujuba_2_crossovers.py               # real data -> results/recombination/zjujuba/
       python3 recomb_prep_zjujuba_2_crossovers.py --simulate 40  # validation on 40 simulated F1s
       options: --runs R1,R2,... (subset), --outdir DIR
"""
import argparse, gzip, sys
from pathlib import Path
import numpy as np
import pandas as pd
from numba import njit

R = Path("/mnt/ssd-4tb/REVIEW")
W = R / "scratch/recomb/zjujuba"
E_ERR, CAP, K, CMIN, NMIN = 0.01, 3.0, 40, 0.5, 3
RHO = 4.6e-8
MINSPAN, MINSUP, MINLOCI = 2_000_000, 12.0, 5
BREAKFRAC = 0.3     # > 30% of F1 switching within 1 Mb = linkage break, not crossovers
breaks = []          # (parent, chrom, start, end, F1 switching, F1)
SUPPORT = 1.5        # evidence > SUPPORT (a y read, or >= 3 x-only reads) bounds a crossover interval
LOG05, LOG1E, LOGE = np.log(0.5), np.log(1 - E_ERR), np.log(E_ERR)


# ----------------------------------------------------------------------------------------------- inputs
def load_markers(path=None):
    m = pd.read_csv(path or W / "markers.tsv.gz", sep="\t", dtype={"chrom": str})
    m["key"] = m.chrom + ":" + m.pos.astype(str)
    return m


def load_counts(run, m, key2i):
    """(nx, ny) uint8 arrays over all markers for one F1; cached as counts/<run>.npz."""
    cache = W / "counts" / f"{run}.npz"
    src = W / "counts" / f"{run}.tsv.gz"
    if cache.exists() and cache.stat().st_mtime > src.stat().st_mtime and \
            cache.stat().st_mtime > (W / "markers.tsv.gz").stat().st_mtime:
        z = np.load(cache)
        return z["nx"], z["ny"]
    nx = np.zeros(len(m), np.uint8); ny = np.zeros(len(m), np.uint8)
    X, Y = m.x.to_numpy(), m.y.to_numpy()
    with gzip.open(src, "rt") as f:
        for line in f:
            c, p, ref, alts, ad = line.rstrip("\n").split("\t")
            i = key2i.get(c + ":" + p)
            if i is None:
                continue
            al = [ref] + alts.split(",")
            try:
                d = [int(v) for v in ad.split(",")]
            except ValueError:
                continue
            cnt = dict(zip(al, d))
            nx[i] = min(cnt.get(X[i], 0), 255); ny[i] = min(cnt.get(Y[i], 0), 255)
    np.savez_compressed(cache, nx=nx, ny=ny)
    return nx, ny


def llr(nx, ny):
    nx = nx.astype(float); ny = ny.astype(float)
    L = (nx + ny) * LOG05 - nx * LOG1E - ny * LOGE
    return np.clip(L, -CAP, CAP)


# ----------------------------------------------------------------------------------------------- phasing
def phase(L, Y):
    """L: markers x F1 evidence (0 = no data); Y: markers x F1 bool (y read seen). Returns phi (+1/-1/0 = dropped),
    consistency c."""
    n, k = L.shape
    TL = np.tanh(L / 2)
    nyF1 = Y.sum(1)
    phi = np.zeros(n); c = np.zeros(n)
    # pass 1: greedy, left to right. If the window cannot extend (it was seeded by a bad marker, or the data changed
    # character), start a new block; blocks are then oriented against each other from the F1 states at their ends.
    S = np.zeros(k); window = []; block = np.full(n, -1); b = 0; rej = 0
    for j in range(n):
        if nyF1[j] < NMIN:
            continue
        if not window:
            phi[j] = 1; c[j] = 1; S = L[j].copy(); window = [j]; block[j] = b; rej = 0; continue
        v = np.tanh(S / 2) * TL[j]
        den = np.abs(v).sum()
        cj = v.sum() / den if den > 0 else 0
        c[j] = cj
        if abs(cj) >= CMIN:
            phi[j] = np.sign(cj); S += phi[j] * L[j]; window.append(j); block[j] = b; rej = 0
            if len(window) > K:
                i0 = window.pop(0); S -= phi[i0] * L[i0]
        else:
            rej += 1
            if (len(window) < 5 and rej >= 10) or rej >= 200:
                b += 1; window = []; rej = 0
    # drop blocks of < 5 markers, then orient each block against the previous one
    ids, cnt = np.unique(block[block >= 0], return_counts=True)
    for i in ids[cnt < 5]:
        phi[block == i] = 0; block[block == i] = -1
    prev = None
    for i in np.unique(block[block >= 0]):
        mk = np.flatnonzero(block == i)
        if prev is not None:
            Sa = (phi[prev[-K:], None] * L[prev[-K:]]).sum(0)
            Sb = (phi[mk[:K], None] * L[mk[:K]]).sum(0)
            if (np.tanh(Sa / 2) * np.tanh(Sb / 2)).sum() < 0:
                phi[mk] *= -1
        prev = mk
    # passes 2-3: both sides, from the accepted markers of the previous pass
    for _ in range(2):
        acc = np.flatnonzero(phi != 0)
        if len(acc) < 2 * K:
            break
        C = np.vstack([np.zeros(k), np.cumsum(phi[acc, None] * L[acc], 0)])   # C[a] = sum of first a accepted
        pos_in_acc = np.searchsorted(acc, np.arange(n))                       # accepted markers before j
        newphi = np.zeros(n); newc = np.zeros(n)
        for j in range(n):
            if nyF1[j] < NMIN:
                continue
            a = pos_in_acc[j]
            is_acc = a < len(acc) and acc[a] == j
            l0, l1 = max(0, a - K), a
            r0 = a + 1 if is_acc else a
            r1 = min(len(acc), r0 + K)
            S = (C[l1] - C[l0]) + (C[r1] - C[r0])
            v = np.tanh(S / 2) * TL[j]
            den = np.abs(v).sum()
            cj = v.sum() / den if den > 0 else 0
            newc[j] = cj
            if abs(cj) >= CMIN:
                newphi[j] = np.sign(cj)
        phi, c = newphi, newc
    return phi, c


# ----------------------------------------------------------------------------------------------- HMM
@njit(cache=True)
def _viterbi(ls, lc, e):
    n = len(e)
    bp = np.zeros((n, 2), np.bool_)   # back-pointer: True = came from the other state
    v0, v1 = e[0] / 2, -e[0] / 2
    for i in range(1, n):
        s0, x0 = v0 + lc[i], v1 + ls[i]
        s1, x1 = v1 + lc[i], v0 + ls[i]
        bp[i, 0] = x0 > s0
        bp[i, 1] = x1 > s1
        v0 = max(s0, x0) + e[i] / 2
        v1 = max(s1, x1) - e[i] / 2
    st = np.zeros(n, np.int8)
    st[n - 1] = 0 if v0 >= v1 else 1
    for i in range(n - 1, 0, -1):
        st[i - 1] = 1 - st[i] if bp[i, st[i]] else st[i]
    return st


def viterbi(pos, e):
    """pos: marker positions; e: evidence for state 0 (homolog 1) vs state 1 (log-ratio). Returns states."""
    d = np.diff(pos, prepend=pos[0]).astype(float)
    r = np.clip(1 - np.exp(-d * RHO), 1e-12, 0.5)
    return _viterbi(np.log(r), np.log(1 - r), e.astype(float))


def clean_segments(pos, e, st, minsup=MINSUP):
    """Merge short segments into their flanks, the weakest first, until stable: every internal segment < MINSPAN;
    chromosome-end segments < MINSPAN/2 if support < minsup or from < MINLOCI independent loci."""
    st = st.copy()
    while True:
        b = np.flatnonzero(np.diff(st)) + 1
        starts = np.r_[0, b]; ends = np.r_[b, len(st)]
        if len(starts) == 1:
            return st
        worst = None
        for s, t in zip(starts, ends):
            span = pos[t - 1] - pos[s]
            sign = 1 if st[s] == 0 else -1
            sup = sign * e[s:t].sum()          # log-likelihood gain of this segment's state over the flipped one
            internal = s > 0 and t < len(st)
            lim = MINSPAN if internal else MINSPAN / 2
            if span >= lim:
                continue
            # independent loci: distinct 2-kb bins with strong evidence for the segment's state (one read pair or
            # one gene-conversion tract can carry several adjacent SNPs)
            sm = sign * e[s:t] > SUPPORT
            nloci = len(np.unique(pos[s:t][sm] // 2000))
            if internal or sup < minsup or nloci < MINLOCI:
                if worst is None or sup < worst[0]:
                    worst = (sup, s, t)
        if worst is None:
            return st
        _, s, t = worst
        st[s:t] = 1 - st[s]


def crossovers(pos, e, st):
    """Switches -> (start, end) between the last strong support of the old state and the first of the new."""
    out = []
    b = np.flatnonzero(np.diff(st)) + 1
    for i in b:
        old, new = st[i - 1], st[i]
        sg_old = 1 if old == 0 else -1
        sg_new = -sg_old
        # look back from i-1 for evidence > 1 for old state, forward from i for new state
        j = i - 1
        while j > 0 and sg_old * e[j] <= SUPPORT:
            j -= 1
        k = i
        while k < len(e) - 1 and sg_new * e[k] <= SUPPORT:
            k += 1
        out.append((int(pos[j]), int(pos[k]), i))
    return out


# ----------------------------------------------------------------------------------------------- driver
def hmm_all(P, EV, runs, minsup=MINSUP):
    """Viterbi + segment cleaning for every F1. Returns states (len(P) x F1, -1 = F1 has no reads at the marker),
    events [(k, start, end, switch index into P)] and the full state path (len(P) x F1; -1 = F1 not usable)."""
    ST = np.full(EV.shape, -1, np.int8); FULL = np.full(EV.shape, -1, np.int8); ev = []
    for k in range(len(runs)):
        e = EV[:, k]
        has = np.flatnonzero(e != 0)
        if len(has) < 50:
            continue
        p_, e_ = P[has], e[has]
        st = clean_segments(p_, e_, viterbi(p_, e_), minsup)
        ST[has, k] = st
        FULL[:, k] = st[np.clip(np.searchsorted(has, np.arange(len(P)), side="right") - 1, 0, len(has) - 1)]
        for s, t, i in crossovers(p_, e_, st):
            ev.append((k, s, t, has[i]))
    return ST, ev, FULL


def call_parent(m, NX, NY, cls, runs, log):
    """Phase from co-segregation; then twice: HMM with conservative cleaning (no internal segment < MINSPAN) and
    re-phase every marker from those F1 haplotypes (markers that do not follow them are dropped); final HMM.
    Returns dict chrom -> (pos, phi, states) of the markers used, events [(run, chrom, start, end)]."""
    sel = (m.cls == cls).to_numpy()
    res, events = {}, []
    for chrom in m.chrom.unique():
        ix = np.flatnonzero(sel & (m.chrom == chrom).to_numpy())
        pos = m.pos.to_numpy()[ix]
        L = llr(NX[ix], NY[ix]); Yr = NY[ix] > 0
        TL = np.tanh(L / 2); nyF1 = Yr.sum(1)
        phi, c = phase(L, Yr)
        n1 = int((phi != 0).sum()); flips = 0
        for _ in range(2):
            keep = np.flatnonzero(phi != 0)
            if len(keep) < 50:
                break
            P = pos[keep]
            _, _, FULL = hmm_all(P, phi[keep, None] * L[keep], runs, minsup=np.inf)
            idx = np.clip(np.searchsorted(P, pos, side="right") - 1, 0, len(P) - 1)
            F = FULL[idx]
            H = np.where(F == 0, 1.0, np.where(F == 1, -1.0, 0.0))       # +1 = F1 carries homolog 1 here
            v = H * TL
            den = np.abs(v).sum(1)
            c = np.where(den > 0, v.sum(1) / np.maximum(den, 1e-12), 0)
            new = np.where((np.abs(c) >= CMIN) & (nyF1 >= NMIN), np.sign(c), 0)
            flips += int(((new != 0) & (phi != 0) & (new != phi)).sum())
            phi = new
        keep = np.flatnonzero(phi != 0)
        P = pos[keep]
        ST, ev, _ = hmm_all(P, phi[keep, None] * L[keep], runs)
        res[chrom] = (P, phi[keep], ST)
        # linkage breaks: a 1-Mb window holding > BREAKFRAC crossovers per F1 (each spread over its interval) cannot be crossovers (that would be
        # > 30 cM/Mb); it means the two sides are not linked in this parent's meiosis as assembled (translocation or
        # misassembly relative to this parent) or a phasing junction error. Switches there are dropped.
        nk = len({k for k, *_ in ev})
        brk = []
        if ev and len(P):
            iv = np.array([(s, t) for _, s, t, _ in ev], float)
            for w0 in np.arange(0, P.max(), 250_000):
                ov = np.clip(np.minimum(iv[:, 1] + 1, w0 + 1_000_000) - np.maximum(iv[:, 0], w0), 0, None)
                f = (ov / (iv[:, 1] + 1 - iv[:, 0])).sum() / max(len(runs), 1)   # overlap-weighted, as the profile
                if f > BREAKFRAC:
                    if brk and w0 <= brk[-1][1]:
                        brk[-1][1] = w0 + 1_000_000
                    else:
                        brk.append([w0, w0 + 1_000_000])
        for b0, b1 in brk:
            nb = sum(1 for _, s, t, _ in ev if s <= b1 and t >= b0)
            breaks.append((cls, chrom, int(b0), int(b1), nb, len(runs)))
            log(f"  {cls} {chrom}: LINKAGE BREAK {b0 / 1e6:.2f}-{b1 / 1e6:.2f} Mb: {nb} of {len(runs)} F1 switch here; dropped")
        sw_count = np.zeros(len(P), int)
        for k, s, t, i in ev:
            if any(s <= b1 and t >= b0 for b0, b1 in brk):
                continue
            events.append((runs[k], chrom, s, t)); sw_count[i] += 1
        frac = sw_count.max() / len(runs) if len(P) else 0
        log(f"  {cls} {chrom}: markers {len(pos)}, phased from co-segregation {n1}, after re-phasing from the F1 "
            f"haplotypes {len(P)} ({len(P) / max(len(pos), 1):.1%}; {flips} phases flipped); crossovers {len(ev)}; "
            f"max switches at one marker {sw_count.max()} ({frac:.0%} of F1){'  PHASE ERROR?' if frac > 0.2 else ''}")
    return res, events


def plot_f1(out, m, NX, NY, runs, haps, chrom, nshow=8):
    """Diagnostic: per F1, the y reads (evidence for homolog 1 up / homolog 2 down) and the HMM state."""
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axs = plt.subplots(nshow, 2, figsize=(14, 1.1 * nshow), sharex=True, squeeze=False)
    for j, P in enumerate(("F", "M")):
        Pp, phi, ST = haps[P][chrom]
        ix = np.flatnonzero(((m.cls == P) & (m.chrom == chrom)).to_numpy())
        pmap = dict(zip(m.pos.to_numpy()[ix], ix))
        rows = np.array([pmap[x] for x in Pp])
        for k in range(min(nshow, len(runs))):
            ax = axs[k, j]
            ny = NY[rows, k] > 0
            ax.scatter(Pp[ny] / 1e6, phi[ny] + np.random.uniform(-.15, .15, ny.sum()), s=1, c="k", lw=0)
            has = ST[:, k] >= 0
            ax.step(Pp[has] / 1e6, 1 - 2 * ST[has, k].astype(float), c="r", lw=1, where="post")
            ax.set_ylim(-1.6, 1.6); ax.set_yticks([]); ax.set_ylabel(runs[k], fontsize=6, rotation=0, ha="right")
            if k == 0: ax.set_title(f"{'female' if P == 'F' else 'male'} meiosis, {chrom}: y reads (dots) at homolog 1 (+1) / 2 (-1), HMM state (red)", fontsize=7)
    axs[-1, 0].set_xlabel("Mb"); axs[-1, 1].set_xlabel("Mb")
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def qc(m, NX, NY, runs):
    rows = []
    for k, run in enumerate(runs):
        r = {"run": run}
        for cls in ("F", "M", "AB"):
            s = (m.cls == cls).to_numpy()
            x, y = NX[s, k].sum(), NY[s, k].sum()
            r[f"{cls}_reads"] = int(x + y); r[f"{cls}_yfrac"] = y / max(x + y, 1)
        r["sites_covered"] = int(((NX[:, k] + NY[:, k]) > 0).sum())
        rows.append(r)
    return pd.DataFrame(rows)


def robust_z(v):
    v = np.asarray(v, float); med = np.median(v); mad = np.median(np.abs(v - med)) * 1.4826
    return (v - med) / max(mad, 1e-9)


def simulate(m, n_f1, rng, depth_mean=2.6, err=0.005, bad=0.03):
    """Simulated NX, NY for n_f1 F1s; truth = list of (parent, run, chrom, pos)."""
    n = len(m)
    runs = [f"SIM{k:03d}" for k in range(n_f1)]
    NX = np.zeros((n, n_f1), np.uint8); NY = np.zeros((n, n_f1), np.uint8)
    truth = []
    chrom = m.chrom.to_numpy(); pos = m.pos.to_numpy(); cls = m.cls.to_numpy()
    true_phase = rng.choice([-1, 1], n)
    is_bad = rng.random(n) < bad
    depth_scale = rng.gamma(8, 1 / 8, n_f1) * depth_mean
    for k in range(n_f1):
        hap = {}   # (parent, chrom) -> homolog index per marker (+1/-1)
        for P in ("F", "M"):
            for c in np.unique(chrom):
                ix = np.flatnonzero(chrom == c)
                L = pos[ix].max()
                nco = rng.poisson(1.5)
                for _ in range(200):   # crossover interference: no two crossovers < 5 Mb apart on one chromatid
                    cos = np.sort(rng.integers(1, L, nco))
                    if nco < 2 or np.diff(cos).min() >= 5_000_000:
                        break
                else:
                    cos = cos[:1]
                h0 = rng.choice([-1, 1])
                h = h0 * (-1) ** np.searchsorted(cos, pos[ix])
                hap[(P, c)] = (ix, h)
                truth += [(P, runs[k], c, int(x)) for x in cos]
        hap_marker = np.zeros(n)
        for P in ("F", "M"):
            for c in np.unique(chrom):
                ix, h = hap[(P, c)]
                s = cls[ix] == P
                hap_marker[ix[s]] = h[s]
        d = rng.poisson(depth_scale[k], n)
        # y-homolog inherited?
        inh_y = np.where(np.isin(cls, ["F", "M"]), hap_marker == true_phase, True)   # AB: always het
        inh_y = np.where(is_bad, rng.random(n) < 0.5, inh_y)
        p_y = np.where(inh_y, 0.5, 0.0) * (1 - err) + err * np.where(inh_y, 0.5, 1)
        ny = rng.binomial(d, p_y)
        NX[:, k] = np.minimum(d - ny, 255); NY[:, k] = np.minimum(ny, 255)
    return runs, NX, NY, truth


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--simulate", type=int, default=0)
    ap.add_argument("--runs", default="")
    ap.add_argument("--outdir", default=str(R / "results/recombination/zjujuba"))
    ap.add_argument("--chroms", default="")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--sim-depth", type=float, default=2.6, help="mean read depth per marker of simulated F1s")
    ap.add_argument("--plot", default="", help="chromosomes to plot F1 haplotypes for (default: the first)")
    ap.add_argument("--markers", default=None, help="marker table (default scratch/recomb/zjujuba/markers.tsv.gz)")
    a = ap.parse_args()
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    logf = open(out / ("stage2_sim.log" if a.simulate else "stage2.log"), "w")

    def log(s):
        print(s); logf.write(s + "\n"); logf.flush()

    m = load_markers(a.markers)
    sub = m.chrom.isin(a.chroms.split(",")).to_numpy() if a.chroms else np.ones(len(m), bool)
    log(f"markers: {sub.sum()} ({m[sub].cls.value_counts().to_dict()})")

    if a.simulate:
        m = m[sub].reset_index(drop=True)
        rng = np.random.default_rng(a.seed)
        runs, NX, NY, truth = simulate(m, a.simulate, rng, depth_mean=a.sim_depth)
    else:
        ena = pd.read_csv(W / "ena_files.tsv", sep="\t")
        alias = dict(zip(ena.run_accession, ena.sample_alias))
        done = sorted(p.name[:-5] for p in (W / "done").glob("*.done"))
        runs = a.runs.split(",") if a.runs else done
        key2i = dict(zip(m.key, range(len(m))))
        NX = np.zeros((len(m), len(runs)), np.uint8); NY = np.zeros_like(NX)   # full marker set (cache), then subset
        for k, run in enumerate(runs):
            NX[:, k], NY[:, k] = load_counts(run, m, key2i)
        NX, NY = NX[sub], NY[sub]
        m = m[sub].reset_index(drop=True)
        log(f"F1 runs: {len(runs)}")

    q = qc(m, NX, NY, runs)
    # pedigree QC before phasing (non-hybrids would distort the co-segregation): AB markers must be ~50% male allele;
    # each parent's specific alleles must be present
    flag = []
    for _, r in q.iterrows():
        f = []
        if not 0.35 <= r.AB_yfrac <= 0.65: f.append(f"AB_male_frac={r.AB_yfrac:.2f}")
        if r.M_yfrac < 0.08: f.append(f"M_yfrac={r.M_yfrac:.2f}")
        if r.F_yfrac < 0.08: f.append(f"F_yfrac={r.F_yfrac:.2f}")
        flag.append(";".join(f))
    q["flag"] = flag
    for it in range(2):   # second round only if crossover-count outliers were found and removed
        use = np.flatnonzero((q.flag == "").to_numpy())
        ru = [runs[k] for k in use]
        log(f"round {it + 1}: phasing and HMM on {len(ru)} F1")
        ev, haps = {}, {}
        for P in ("F", "M"):
            log(f"parent {P}:")
            res, ev[P] = call_parent(m, NX[:, use], NY[:, use], P, ru, log)
            haps[P] = res
        for P in ("F", "M"):
            cnt = pd.Series([r for r, *_ in ev[P]], dtype=object).value_counts()
            q[f"CO_{P}"] = np.where(q.run.isin(ru), q.run.map(cnt).fillna(0), np.nan)
        new_out = np.zeros(len(q), bool)
        for P in ("F", "M"):
            ok = (q.flag == "").to_numpy()
            z = np.full(len(q), np.nan); z[ok] = robust_z(q.loc[ok, f"CO_{P}"])
            q[f"z_{P}"] = np.round(z, 2)
            o = ok & (np.abs(z) > 4)
            q.loc[o, "flag"] = q.loc[o, "flag"].map(lambda s, P=P: (s + ";" if s else "") + f"CO_{P}_outlier")
            new_out |= o
        if not new_out.any() or a.simulate:
            break
    runs_used = ru
    for P in ("F", "M"):
        np.savez_compressed(out / f"haplotypes_{P}{'_sim' if a.simulate else ''}.npz", runs=np.array(runs_used),
                            **{f"{c}_{x}": v for c, r in haps[P].items() for x, v in zip(("pos", "phi", "state"), r)})

    keepcols = [runs.index(r) for r in runs_used]
    for c0 in (a.plot.split(",") if a.plot else [m.chrom.iloc[0]]):
        plot_f1(out / f"f1_haplotypes_{c0}{'_sim' if a.simulate else ''}.png", m, NX[:, keepcols], NY[:, keepcols],
                runs_used, haps, c0)
    if a.simulate:
        # match: called interval (padded 100 kb) contains a true CO of the same run/chrom/parent; one-to-one greedy
        for P in ("F", "M"):
            T = [t for t in truth if t[0] == P]
            C = ev[P]
            used = set(); tp = 0; widths = []; errs = []
            tdf = {}
            for _, run, c, x in T:
                tdf.setdefault((run, c), []).append(x)
            for idx, (run, c, s, t) in enumerate(C):
                cand = [x for x in tdf.get((run, c), []) if s - 100_000 <= x <= t + 100_000 and (run, c, x) not in used]
                if cand:
                    x = min(cand, key=lambda x: abs(x - (s + t) / 2)); used.add((run, c, x)); tp += 1
                    widths.append(t - s); errs.append(0 if s <= x <= t else min(abs(x - s), abs(x - t)))
            log(f"SIM {P}: true {len(T)}, called {len(C)}, matched {tp} (sensitivity {tp / max(len(T), 1):.3f}, "
                f"precision {tp / max(len(C), 1):.3f}); interval width median {np.median(widths) / 1e3:.0f} kb, "
                f"90th pct {np.percentile(widths, 90) / 1e3:.0f} kb; true CO outside interval {np.mean(np.array(errs) > 0):.3f}"
                f" (by median {np.median([x for x in errs if x > 0] or [0]) / 1e3:.1f} kb, max {max(errs) / 1e3:.1f} kb)")
            # where are the misses? near chromosome ends?
            miss = [(run, c, x) for _, run, c, x in T if (run, c, x) not in used]
            pd.DataFrame(T, columns=["parent", "run", "chrom", "pos"]).assign(
                found=[(r, c, x) in used for _, r, c, x in T]).to_csv(out / f"sim_truth_{P}.tsv", sep="\t", index=False)
            pd.DataFrame(C, columns=["run", "chrom", "start", "end"]).to_csv(out / f"sim_calls_{P}.tsv", sep="\t", index=False)
            # detection inside vs outside the v2 call (a lower rate inside would fake suppression)
            calls = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t")
            calls = calls[(calls.species == "zjujuba") & (calls.version == "v2")].set_index("chromosome")
            inn = np.array([calls.loc[c].peri_start <= x <= calls.loc[c].peri_end for _, _, c, x in T])
            fnd = np.array([(r, c, x) in used for _, r, c, x in T])
            log(f"   sensitivity inside the v2 call {fnd[inn].mean():.3f} (n={inn.sum()}), outside {fnd[~inn].mean():.3f}; "
                "per chromosome inside: " + ", ".join(f"{c[-4:-2]}:{fnd[inn & (np.array([t[2] for t in T]) == c)].mean():.2f}"
                                                      for c in calls.index if (inn & (np.array([t[2] for t in T]) == c)).any()))
            if miss:
                cl = m.groupby("chrom").pos.max().to_dict()
                dend = np.array([min(x, cl[c] - x) for _, c, x in miss])
                log(f"   misses: {len(miss)}, {np.mean(dend < 1e6):.2f} within 1 Mb of a chromosome end")
        q.to_csv(out / "sim_qc.tsv", sep="\t", index=False)
        return

    q["alias"] = q.run.map(alias)
    q.to_csv(out / "f1_qc.tsv", sep="\t", index=False)
    keep = set(q.run[q.flag == ""])
    log(f"F1 kept {len(keep)} of {len(runs)}; flagged: " +
        "; ".join(f"{r.run}({r.alias}): {r.flag}" for _, r in q[q.flag != ""].iterrows()))
    for P in ("F", "M"):
        qq = q[q.run.isin(keep)]
        log(f"{P}: crossovers per meiosis mean {qq[f'CO_{P}'].mean():.2f}, median {qq[f'CO_{P}'].median():.0f} "
            f"-> {qq[f'CO_{P}'].mean() / 12:.2f} per chromosome; implied map {qq[f'CO_{P}'].mean() * 100:.0f} cM "
            f"(paper JoinMap: female 1,842, male 1,814 cM)")
    rows = []
    for P in ("F", "M"):
        for run, c, s, t in ev[P]:
            if run in keep:   # outliers flagged in the last round are dropped without another round
                rows.append((c, s, t, P, run))
    E = pd.DataFrame(rows, columns=["chrom", "start", "end", "parent", "run"]).sort_values(["chrom", "start"])
    E.to_csv(out / "events_by_parent.tsv", sep="\t", index=False)
    pd.DataFrame(breaks, columns=["parent", "chrom", "start", "end", "f1_switching", "f1"]).to_csv(
        out / "linkage_breaks.tsv", sep="\t", index=False)
    with open(out / "events.tsv", "w") as f:
        f.write(f"# meioses={2 * len(keep)}\n")
        E[["chrom", "start", "end"]].to_csv(f, sep="\t", index=False)
    w = E.end - E.start
    log(f"events.tsv: {len(E)} crossovers, meioses={2 * len(keep)}; interval width median {w.median() / 1e3:.0f} kb, "
        f"90th pct {w.quantile(.9) / 1e3:.0f} kb")
    blind_and_inout(out, haps, E, len(keep), log)


def blind_and_inout(out, haps, E, nkeep, log, minblind=1_000_000):
    """Blind regions per parent (no used marker for > 1 Mb, incl. chromosome ends: a crossover there cannot be seen
    or, inside the chromosome, only with an interval spanning the gap) and per-parent crossover density inside vs
    outside the v2 call (overlap-weighted, cM/Mb = crossovers / meioses / Mb * 100)."""
    cs = pd.read_csv(R / "scratch/zjujuba/chrom.sizes", sep="\t", header=None, index_col=0)[1]
    calls = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t")
    calls = calls[(calls.species == "zjujuba") & (calls.version == "v2")].set_index("chromosome")
    br, io = [], []
    for P in ("F", "M"):
        for c in cs.index:
            if c not in haps[P]:
                continue
            pos = haps[P][c][0]; L = cs[c]
            edges = np.r_[0, pos, L]
            for a, b in zip(edges[:-1], edges[1:]):
                if b - a > minblind:
                    br.append((P, c, int(a), int(b)))
            s, e = calls.loc[c].peri_start, calls.loc[c].peri_end
            blind_in = sum(max(0, min(b, e) - max(a, s)) for q, cc, a, b in br if q == P and cc == c)
            ev = E[(E.parent == P) & (E.chrom == c)]
            st, en = ev.start.to_numpy(float), ev.end.to_numpy(float) + 1
            ov = np.clip(np.minimum(en, e) - np.maximum(st, s), 0, None) / np.maximum(en - st, 1)
            cin = ov.sum(); cout = len(ev) - cin
            io.append(dict(parent=P, chrom=c, call_mb=round((e - s) / 1e6, 2), call_blind_frac=round(blind_in / (e - s), 2),
                           co=len(ev), co_in=round(cin, 1),
                           cM_Mb_in=round(cin / nkeep / ((e - s) / 1e6) * 100, 3),
                           cM_Mb_out=round(cout / nkeep / ((L - (e - s)) / 1e6) * 100, 3)))
    pd.DataFrame(br, columns=["parent", "chrom", "start", "end"]).to_csv(out / "blind_regions.tsv", sep="\t", index=False)
    io = pd.DataFrame(io); io["in_out"] = (io.cM_Mb_in / io.cM_Mb_out).round(3)
    io.to_csv(out / "parent_inout.tsv", sep="\t", index=False)
    log("per-parent density inside / outside the v2 call (parent_inout.tsv; call_blind_frac = share of the call in that "
        "parent's blind regions):\n" + io.to_string(index=False))


if __name__ == "__main__":
    main()
