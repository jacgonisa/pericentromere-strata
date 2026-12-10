#!/usr/bin/env python3
"""B. rapa crossovers on our assembly GCA_052186715.1 (cv. MIZ1 Mizuna, subsp. nipposinica, NOT Chiifu;
scratch/brapa/genome.fa, chromosomes A01..A10) for the recombination check of the pericentromere calls (Robin, via
Jacob, 2026-12-10; brief scratch/recomb/BRIEF.md).

events.tsv (used by scripts/recomb_profile.py brapa):
  Markelz RJC et al. 2017 G3 7:2259, doi:10.1534/g3.117.043000 (PMC5499133): R500 (yellow sarson) x IMB211 RILs,
  genotyped from RNA-seq (reads SRP022220) against Chiifu v1.5. Per-RIL genotypes are public in the authors' repository
  https://github.com/rjcmarkelz/brassica_genetic_map_paper (commit fb6d25618a47f482c7c8febcc13731b4aab1c1cb):
    data/bins/bin-genotypes_ref1.5_v0.1.1.tsv   1,527 genotype bins (chr, bin-mid, bin-start, bin-end on Chiifu v1.5)
                                                x 124 RILs, calls R500 / IMB211 / HET (HET treated as missing)
    output/Brassica_F8_v2.2_gen.csv             the final R/qtl map (1,451 of these bins, id = chr x bin-mid, cM)
  Only bins in the final map are used (their cM serves the order filter). Crossovers are called per RIL: per
  chromosome, bins in physical order on Mizuna, missing calls skipped, singleton genotype flips removed; each switch
  of parental genotype between consecutive bins = one crossover, interval = from the lifted end of the left bin to
  the lifted start of the right bin. Meioses: a RIL carries ~2x the breakpoints of one gamete (selfing to
  homozygosity; R/qtl RIL-by-selfing map expansion 2r/(1+2r)), so each RIL is counted as 2 meioses
  ("# meioses=248"), which puts cM/Mb on a per-meiosis scale (relative landscape unaffected).
Old assembly: Chiifu v1.5 from BRAD, http://39.100.233.196:82/download_genome/Brassica_Genome_data/Brara_Chiifu_V1.5/
  Brapa_sequence_v1.5.fa.gz (81,573,054 bytes, md5 792476aaf808def62f5f128c389b6960). Not the Ensembl Brapa_1.0
  copy in scratch/brapa/ref_genome.fa: its A05, A07 and A09 are shorter than the bins' extents.
Lift: Chiifu v1.5 -> Mizuna with scripts/recomb_lift.py (+-250 bp, minimap2 -x sr, MAPQ >= 30, >= 80% aligned,
  --chrom-map A01..A10 -> A01..A10). Every bin's start and end SNP are lifted, each from anchors at offsets 0, +-1, 2,
  3, 5, 10 kb (implied positions > 100 kb from the median are discarded; nearest anchor used); a bin is placed if at
  least one of its two ends is, and placed bins whose lifted ends are > 1 Mb apart are dropped. Bins whose cM order
  disagrees with their Mizuna order are dropped (per chromosome, longest run with non-decreasing cM).
Lift-bias check (lift_bias.tsv): bins and crossovers inside vs outside the v2 call on Mizuna; unplaced bins and the
  crossovers called on Chiifu v1.5 (all map bins, map order) classified by linear interpolation of their Chiifu
  position between kept bins.

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_brapa.py
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_profile.py brapa
"""
import bisect, subprocess
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
PY = "/home/jg2070/miniforge3/bin/python3"; SAM = "/home/jg2070/miniforge3/envs/teltrack/bin/samtools"
SP = "brapa"
W = R / "scratch/recomb/work_brapa"; DL = R / "scratch/recomb/dl_brapa"; REF = R / "scratch/recomb/refs/Chiifu_v1.5"
O = R / f"results/recombination/{SP}"
NEW = R / "scratch/brapa/genome.fa"; OLD = REF / "Chiifu_v1.5.fa"
for d in (W, DL, REF, O):
    d.mkdir(parents=True, exist_ok=True)
GH = "https://raw.githubusercontent.com/rjcmarkelz/brassica_genetic_map_paper/fb6d25618a47f482c7c8febcc13731b4aab1c1cb/"
BRAD = "http://39.100.233.196:82/download_genome/Brassica_Genome_data/Brara_Chiifu_V1.5/Brapa_sequence_v1.5.fa.gz"
OFFS = [0, 1000, -1000, 2000, -2000, 3000, -3000, 5000, -5000, 10000, -10000]
CHR = [f"A{i:02d}" for i in range(1, 11)]


def sh(c):
    subprocess.run(c, shell=True, check=True)


def lis_keep(cm):
    tails, tidx, prev = [], [], [-1] * len(cm)
    for i, v in enumerate(cm):
        k = bisect.bisect_right(tails, v)
        if k == len(tails):
            tails.append(v); tidx.append(i)
        else:
            tails[k] = v; tidx[k] = i
        prev[i] = tidx[k - 1] if k else -1
    out, i = [], tidx[-1] if tidx else -1
    while i >= 0:
        out.append(i); i = prev[i]
    return sorted(out)


def call_cos(G, lo, hi):
    """G: bins x RILs (strings, None = missing), bins in order; lo/hi: interval ends per bin. -> (ril, start, end)."""
    ev = []
    for j in range(G.shape[1]):
        g = G[:, j]; ok = np.array([x in ("R500", "IMB211") for x in g]); idx = np.flatnonzero(ok); s = g[ok]
        if len(s) < 2:
            continue
        keep = np.ones(len(s), bool)
        for i in range(1, len(s) - 1):
            if s[i - 1] == s[i + 1] != s[i]:
                keep[i] = False
        idx, s = idx[keep], s[keep]
        for i in np.flatnonzero(s[1:] != s[:-1]):
            a, b = idx[i], idx[i + 1]
            x, y = hi[a], lo[b]
            ev.append((j, min(x, y), max(x, y)))
    return ev


def main():
    for f in ("data/bins/bin-genotypes_ref1.5_v0.1.1.tsv", "output/Brassica_F8_v2.2_gen.csv"):
        if not (DL / Path(f).name).exists():
            sh(f"curl -s -o {DL / Path(f).name} {GH}{f}")
    if not OLD.exists():
        sh(f"curl -s -o {REF}/Brapa_sequence_v1.5.fa.gz {BRAD}")
        assert subprocess.run(["md5sum", f"{REF}/Brapa_sequence_v1.5.fa.gz"], capture_output=True, text=True).stdout.startswith("792476aaf808def62f5f128c389b6960")
        sh(f"gunzip -c {REF}/Brapa_sequence_v1.5.fa.gz > {OLD} && {SAM} faidx {OLD}")
    b = pd.read_csv(DL / "bin-genotypes_ref1.5_v0.1.1.tsv", sep="\t")
    rils = [c for c in b.columns if c.startswith("RIL_")]
    b["id"] = b.chr + "x" + b["bin-mid"].astype(str)
    m = pd.read_csv(DL / "Brassica_F8_v2.2_gen.csv", header=None, skiprows=1, usecols=[0, 1, 2], names=["id", "lg", "cM"])
    summ = [("bins in bin-genotypes_ref1.5_v0.1.1.tsv", len(b)), ("RILs", len(rils)), ("bins in final map v2.2", len(m))]
    b = b.merge(m, on="id"); assert (b.lg == b.chr).all()
    b = b.rename(columns={"chr": "chrom", "bin-start": "bstart", "bin-end": "bend", "bin-mid": "bmid"})
    # ---- lift both ends of each bin
    out = W / "anchors_lifted.tsv"
    if not out.exists():
        L = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
        a = [(r.chrom, p + o, f"{r.id}|{k}", o) for r in b.itertuples() for k, p in (("s", r.bstart), ("e", r.bend))
             for o in OFFS if 1 <= p + o <= L[r.chrom]]
        pd.DataFrame(a, columns=["chrom", "pos", "id", "offset"]).to_csv(W / "anchors.tsv", sep="\t", index=False)
        (W / "chrommap.tsv").write_text("".join(f"{c}\t{c}\n" for c in CHR))
        sh(f"{PY} {R}/scripts/recomb_lift.py --old {OLD} --new {NEW} --in {W}/anchors.tsv --out {out} --threads 6 "
           f"--chrom-map {W}/chrommap.tsv 2> {O}/lift.log")
    l = pd.read_csv(out, sep="\t", dtype={"id": str})
    summ.append(("bin ends placed at the SNP itself (offset 0)", int((l.offset == 0).sum())))
    l["impl"] = np.where(l.strand == "+", l.new_pos - l.offset, l.new_pos + l.offset)
    l["med"] = l.groupby("id").impl.transform("median"); l = l[(l.impl - l.med).abs() <= 100_000].copy()
    l["aoff"] = l.offset.abs()
    e = l.sort_values(["id", "aoff"]).groupby("id").head(1)
    e[["bin", "end"]] = e.id.str.split("|", expand=True)
    p = e.pivot(index="bin", columns="end", values="impl")
    summ.append(("bin ends placed (anchors +-10 kb), of 2 x bins", int(p.notna().sum().sum())))
    b = b.join(p.rename(columns={"s": "ns", "e": "ne"}), on="id")
    b["nlo"] = b[["ns", "ne"]].min(axis=1); b["nhi"] = b[["ns", "ne"]].max(axis=1)
    placed = b.nlo.notna(); summ.append(("bins placed (>= 1 end)", int(placed.sum())))
    wide = placed & ((b.nhi - b.nlo) > 1e6); summ.append(("dropped: lifted bin ends > 1 Mb apart", int(wide.sum())))
    b.loc[wide, ["nlo", "nhi"]] = np.nan
    b["nmid"] = (b.nlo + b.nhi) / 2
    # ---- crossovers on Chiifu v1.5 (all map bins, map order)
    before = []
    for c, g in b.groupby("chrom", sort=False):
        g = g.sort_values("cM", kind="stable")
        for j, s, e_ in call_cos(g[rils].to_numpy(dtype=object), g.bstart.to_numpy(), g.bend.to_numpy()):
            before.append((c, j, s, e_))
    before = pd.DataFrame(before, columns=["chrom", "ril", "start", "end"])
    # ---- filter + crossovers on Mizuna
    d = b[b.nmid.notna()].copy()
    kept, n_order = [], 0
    for c, g in d.groupby("chrom", sort=False):
        g = g.sort_values("nmid"); k = lis_keep(g.cM.to_list()); n_order += len(g) - len(k); kept.append(g.iloc[k])
    d = pd.concat(kept)
    summ += [("dropped: unplaced", int(b.nmid.isna().sum() - wide.sum())),
             ("dropped: cM order disagrees with Mizuna order", n_order), ("bins used", len(d))]
    d[["id", "chrom", "cM", "bstart", "bend", "nlo", "nhi"]].rename(
        columns={"bstart": "chiifu15_start", "bend": "chiifu15_end", "nlo": "mizuna_lo", "nhi": "mizuna_hi"}).to_csv(
        O / "markers_lifted.tsv", sep="\t", index=False, float_format="%.0f")
    ev = []
    for c, g in d.groupby("chrom", sort=False):
        g = g.sort_values("nmid")
        for j, s, e_ in call_cos(g[rils].to_numpy(dtype=object), g.nlo.to_numpy(int), g.nhi.to_numpy(int)):
            ev.append((c, s, e_, rils[j]))
    ev = pd.DataFrame(ev, columns=["chrom", "start", "end", "ril"])
    meioses = 2 * len(rils)
    with open(O / "events.tsv", "w") as fh:
        fh.write(f"# meioses={meioses}\n"); ev[["chrom", "start", "end"]].to_csv(fh, sep="\t", index=False)
    ev.to_csv(O / "events_by_ril.tsv", sep="\t", index=False)
    summ += [("crossovers called on Chiifu v1.5 (all map bins, map order)", len(before)),
             ("crossovers called on Mizuna (events.tsv)", len(ev)), ("meioses (2 per RIL)", meioses)]
    pd.DataFrame(summ, columns=["item", "n"]).to_csv(O / "lift_summary.tsv", sep="\t", index=False)
    # ---- lift-bias check
    cl = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    cl = cl[(cl.species == SP) & (cl.version == "v2")]
    rows = []
    for r in cl.itertuples():
        c, ps, pe = r.chromosome, r.peri_start, r.peri_end
        a = b[b.chrom == c]; ref = d[d.chrom == c].sort_values("bmid")
        est = np.where(a.nmid.notna(), a.nmid, np.interp(a.bmid, ref.bmid, ref.nmid))
        ins = (est >= ps) & (est <= pe); plc = a.nmid.notna().to_numpy(); kp = a.id.isin(set(d.id)).to_numpy()
        bb = before[before.chrom == c]
        bi = np.interp((bb.start + bb.end) / 2, ref.bmid, ref.nmid); bi = (bi >= ps) & (bi <= pe)
        e_ = ev[ev.chrom == c]; em = (e_.start + e_.end) / 2; ein = (em >= ps) & (em <= pe)
        rin = ref[(ref.nmid >= ps) & (ref.nmid <= pe)]
        rows.append(dict(chrom=c, call_mb=round((pe - ps) / 1e6, 2),
                         chiifu_call_extent_mb=round((rin.bmid.max() - rin.bmid.min()) / 1e6, 2) if len(rin) > 1 else np.nan,
                         bins_in=int(ins.sum()), bins_out=int((~ins).sum()),
                         placed_in=int((plc & ins).sum()), placed_out=int((plc & ~ins).sum()),
                         used_in=int((kp & ins).sum()), used_out=int((kp & ~ins).sum()),
                         co_chiifu_in=int(bi.sum()), co_chiifu_out=int((~bi).sum()),
                         co_mizuna_in=int(ein.sum()), co_mizuna_out=int((~ein).sum())))
    t = pd.DataFrame(rows); tot = t.drop(columns="chrom").sum(); tot["chrom"] = "all"
    t = pd.concat([t, tot.to_frame().T]).reset_index(drop=True)
    num = t.columns.drop("chrom"); t[num] = t[num].astype(float)
    for k in ("placed", "used"):
        t[f"{k}_rate_in"] = (t[f"{k}_in"] / t.bins_in).round(3); t[f"{k}_rate_out"] = (t[f"{k}_out"] / t.bins_out).round(3)
    t["co_ratio_in"] = (t.co_mizuna_in / t.co_chiifu_in.replace(0, np.nan)).round(3)
    t["co_ratio_out"] = (t.co_mizuna_out / t.co_chiifu_out.replace(0, np.nan)).round(3)
    t.to_csv(O / "lift_bias.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False)); print(t.to_string(index=False))


if __name__ == "__main__":
    main()
