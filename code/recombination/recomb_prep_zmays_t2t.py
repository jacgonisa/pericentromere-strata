#!/usr/bin/env python3
"""Maize crossovers on the Mo17 T2T assembly (GCA_022117705.1; scratch/zmays_t2t/genome.fa, chromosomes 1..10) for the
recombination check of the pericentromere calls (Robin, via Jacob, 2026-12-10; brief scratch/recomb/BRIEF.md).

events.tsv (used by scripts/recomb_profile.py zmays_t2t):
  Liu H et al. 2015 BMC Genomics 16:1078, doi:10.1186/s12864-015-2242-5 (PMC4687334), Additional file 13 = Table S7
  (12864_2015_2242_MOESM13_ESM.xlsx), sheet "syn10 (280 lines)": IBM Syn10 doubled haploids, B73 x Mo17 intermated for
  10 generations then doubled, 280 lines x 6,618 bins, genotypes A/B, bin position in Mb on B73 RefGen_v2 (25-kb
  steps), linkage-group order and cM. Reads SRP018832 (not used).
  Crossovers are called per line here: per chromosome, markers in physical order on Mo17, missing calls skipped,
  singleton genotype flips (one marker differing from two agreeing neighbours) removed, then every switch of parental
  genotype between consecutive markers = one crossover, interval = the two flanking marker positions on Mo17.
  Meioses: each DH line carries the breakpoints of ~10 generations of intermating. Liu et al. correct the observed map
  by a map-expansion factor of 6.5 (Table S7 footnote d: adjusted cM = observed cM / 6.5), i.e. one line ~ 6.5
  meioses' worth of crossovers. "# meioses=1820" (280 x 6.5) therefore gives cM/Mb on the authors' adjusted
  (per-meiosis) scale. The relative landscape does not depend on this choice.
Lift: B73 RefGen_v2 = Ensembl Plants release 17 Zea_mays.AGPv2.17.dna.chromosome.{1..10}.fa.gz (sum checksums
  verified against the release CHECKSUMS file) -> Mo17 with scripts/recomb_lift.py (+-250 bp, minimap2 -x sr,
  MAPQ >= 30, >= 80% aligned, --chrom-map 1..10 -> 1..10). Bin positions are bin centres at 25-kb resolution, so
  each marker is lifted from up to 19 anchor points (offset 0, +-1, 2, 3, 5, 7.5, 10, 15, 20, 25 kb) instead of the
  single nominal point, which would fail whenever the nominal point falls in a B73-specific TE: the anchors of a
  marker are converted to an implied marker position (anchor - offset on +, + offset on -), anchors more than 100 kb
  from the marker's median implied position are discarded, and the one closest to the nominal point is used.
  Dropped: linkage group 11 (7 chr7 bins forming a separate small group), 4 chr8-named bins in linkage group 2 (the
  B73 v2 misassembly of their Fig. S4), unplaced markers, and markers whose cM order disagrees with their Mo17
  order (per chromosome, the longest run with non-decreasing cM in Mo17 order is kept). Counts in lift_summary.tsv.
Lift-bias check (lift_bias.tsv): markers and crossovers are classified inside/outside the v2 call on Mo17; unplaced
  markers by linear interpolation of their B73 position between the nearest placed markers (B73 -> Mo17), and
  crossovers called on B73 (all markers, linkage-map order) by the interpolated position of their midpoint.
Second check (README only): Kianian PF et al. 2018 Nat Commun 9:2370, doi:10.1038/s41467-018-04562-5, Supplementary
  Data 1 (41467_2018_4562_MOESM4_ESM.xlsx): 4,455 SNPs, B73 v2 position, male and female cM from B73 x Mo17
  backcrosses (257 meioses). Each SNP is lifted (same anchor scheme, offsets up to +-10 kb), sex-averaged cM, the
  same order filter, intervals between consecutive kept SNPs weighted delta cM / 100 -> genetic_map_kianian2018.tsv
  (events format, "# meioses=1" = cM/Mb); in/out-of-call cM/Mb per chromosome in kianian_inout.tsv.

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_zmays_t2t.py           (download, lift, events, checks)
         bash scripts/recomb_prep_zmays_t2t_profile.sh   (recomb_profile.py with config/centromeres/zmays.tsv, as
                                                       config/centromeres/zmays_t2t.tsv does not exist)
"""
import subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
PY = "/home/jg2070/miniforge3/bin/python3"
SAM = "/home/jg2070/miniforge3/envs/teltrack/bin/samtools"
W = R / "scratch/recomb/work_maize"; DL = R / "scratch/recomb/dl_maize"; REF = R / "scratch/recomb/refs/B73_AGPv2"
O = R / "results/recombination/zmays_t2t"
NEW = R / "scratch/zmays_t2t/genome.fa"; OLD = REF / "B73v2.fa"
for d in (W, DL, REF, O):
    d.mkdir(parents=True, exist_ok=True)
LIU = ("https://static-content.springer.com/esm/art%3A10.1186%2Fs12864-015-2242-5/MediaObjects/"
       "12864_2015_2242_MOESM13_ESM.xlsx")             # 13,392,814 bytes
KIA = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-018-04562-5/MediaObjects/"
       "41467_2018_4562_MOESM4_ESM.xlsx")               # 129,607 bytes
ENS = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-17/fasta/zea_mays/dna/"
MEIOSES_PER_LINE = 6.5
OFFS = [0, 1000, -1000, 2000, -2000, 3000, -3000, 5000, -5000, 7500, -7500, 10000, -10000, 15000, -15000,
        20000, -20000, 25000, -25000]


def sh(c):
    subprocess.run(c, shell=True, check=True)


def download():
    if not (DL / "liu_TableS7.xlsx").exists():
        sh(f"curl -sL -A Mozilla/5.0 -o {DL}/liu_TableS7.xlsx '{LIU}'")
    if not (DL / "kianian_SD1.xlsx").exists():
        sh(f"curl -sL -A Mozilla/5.0 -o {DL}/kianian_SD1.xlsx '{KIA}'")
    if not OLD.exists():
        sh(f"curl -s -o {REF}/CHECKSUMS {ENS}CHECKSUMS")
        ck = {l.split()[2]: l.split()[:2] for l in open(REF / "CHECKSUMS")}
        for c in range(1, 11):
            f = f"Zea_mays.AGPv2.17.dna.chromosome.{c}.fa.gz"
            sh(f"curl -s -o {REF}/{f} {ENS}{f}")
            s = subprocess.run(["sum", str(REF / f)], capture_output=True, text=True).stdout.split()[:2]
            assert [int(x) for x in s] == [int(x) for x in ck[f]], f
        sh(f"for c in 1 2 3 4 5 6 7 8 9 10; do zcat {REF}/Zea_mays.AGPv2.17.dna.chromosome.$c.fa.gz; done "
           f"| sed -E 's/^>([0-9]+) .*/>\\1/' > {OLD} && rm {REF}/Zea_mays.AGPv2.17.dna.chromosome.*.fa.gz")
        sh(f"{SAM} faidx {OLD}")


def lift(pos, tag):
    """pos: DataFrame id, chrom (B73), pos. Returns id -> (new_chrom, new_pos, strand, n_anchor) via anchors."""
    L = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
    out = W / f"{tag}_anchors_lifted.tsv"
    if not out.exists():
        rows = [(r.chrom, r.pos + o, r.id, o) for r in pos.itertuples() for o in OFFS_T[tag]
                if 1 <= r.pos + o <= L[r.chrom]]
        pd.DataFrame(rows, columns=["chrom", "pos", "id", "offset"]).to_csv(W / f"{tag}_anchors.tsv", sep="\t",
                                                                           index=False)
        (W / "chrommap.tsv").write_text("".join(f"{c}\t{c}\n" for c in range(1, 11)))
        sh(f"{PY} {R}/scripts/recomb_lift.py --old {OLD} --new {NEW} --in {W}/{tag}_anchors.tsv --out {out} "
           f"--threads 6 --chrom-map {W}/chrommap.tsv 2> {O}/lift_{tag}.log")
    l = pd.read_csv(out, sep="\t", dtype={"chrom": str, "new_chrom": str, "id": str})
    l["impl"] = np.where(l.strand == "+", l.new_pos - l.offset, l.new_pos + l.offset)
    l["med"] = l.groupby("id").impl.transform("median")
    n_exact = int((l.offset == 0).sum())
    l = l[(l.impl - l.med).abs() <= 100_000].copy()
    l["aoff"] = l.offset.abs()
    b = l.sort_values(["id", "aoff"]).groupby("id").head(1).set_index("id")
    return b[["new_chrom", "impl", "strand", "aoff"]].rename(columns={"impl": "new_pos"}), n_exact


OFFS_T = {"liu": OFFS, "kianian": [o for o in OFFS if abs(o) <= 10000]}


def lis_keep(cm):
    """indices of a longest non-decreasing subsequence of cm (patience sorting)."""
    import bisect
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


def call_cos(G, pos):
    """G: markers x lines array of 'A'/'B'/None in marker order; pos: (start,end) arrays per marker (bp).
    Returns list of (line_index, start, end) after removing singleton flips."""
    ev = []
    for j in range(G.shape[1]):
        g = G[:, j]; ok = np.array([x in ("A", "B") for x in g])
        idx = np.flatnonzero(ok); s = g[ok]
        if len(s) < 2:
            continue
        keep = np.ones(len(s), bool)
        for i in range(1, len(s) - 1):
            if s[i - 1] == s[i + 1] != s[i]:
                keep[i] = False
        idx, s = idx[keep], s[keep]
        for i in np.flatnonzero(s[1:] != s[:-1]):
            a, b = idx[i], idx[i + 1]
            ev.append((j, min(pos[a], pos[b]), max(pos[a], pos[b])))
    return ev


def calls():
    c = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    c = c[(c.species == "zmays_t2t") & (c.version == "v2")]
    return {r.chromosome: (r.peri_start, r.peri_end, r.size) for r in c.itertuples()}


def interp(old_chrom_pos, placed):
    """B73 position -> Mo17 position by linear interpolation between placed markers (old_pos, new_pos), monotone."""
    p = placed.sort_values("old_pos")
    return np.interp(old_chrom_pos, p.old_pos.to_numpy(), p.new_pos.to_numpy())


def main():
    download()
    import openpyxl
    wb = openpyxl.load_workbook(DL / "liu_TableS7.xlsx", read_only=True)
    rows = list(wb["syn10 (280 lines)"].iter_rows(values_only=True))
    hdr = ["lg", "id", "rf", "cM", "adj", "mb"] + [x if x else f"empty{i}" for i, x in enumerate(rows[1][6:])]
    df = pd.DataFrame([r for r in rows[2:] if r[1] is not None], columns=hdr)
    lines = [x for x in rows[1][6:] if x]          # 280 IBM lines; 15 trailing header cells are empty
    assert len(lines) == 280 and df[[h for h in hdr if h.startswith("empty")]].isna().all().all()
    df["chrom"] = df.id.str.slice(3, 5).str.lstrip("0"); df["pos"] = (df.mb * 1e6).round().astype(int)
    df["lg"] = df.lg.astype(int).astype(str); df["cM"] = df.cM.astype(float)
    n_in = len(df)
    summ = [("Liu2015 Syn10 bins in Table S7 (280 lines)", n_in)]
    li, n_exact = lift(df[["id", "chrom", "pos"]], "liu")
    summ += [("bins placed at the nominal point alone (offset 0)", n_exact),
             ("bins placed using anchors within +-25 kb", int(df.id.isin(li.index).sum()))]
    df = df.join(li, on="id")
    cl = calls()
    # ---- crossovers on B73 (before lifting): all bins of linkage groups 1..10, linkage-map order
    G0 = df[df.lg != "11"]
    before = []
    for lg, g in G0.groupby("lg", sort=False):
        for j, s, e in call_cos(g[lines].to_numpy(dtype=object), g.pos.to_numpy()):
            before.append((lg, j, s, e))
    before = pd.DataFrame(before, columns=["chrom", "line", "start", "end"])
    # ---- filtering for the Mo17 call
    d = df[df.lg != "11"].copy()
    summ.append(("dropped: linkage group 11", int((df.lg == "11").sum())))
    m = d.chrom != d.lg
    summ.append(("dropped: chr8-named bins in linkage group 2", int(m.sum()))); d = d[~m]
    m = d.new_pos.isna(); summ.append(("dropped: unplaced", int(m.sum())))
    placed_all = d[~m].copy()
    d = d[~m].copy(); d["new_pos"] = d.new_pos.astype(int)
    kept = []
    n_order = 0
    for c, g in d.groupby("lg", sort=False):
        g = g.sort_values("new_pos")
        k = lis_keep(g.cM.to_list()); n_order += len(g) - len(k)
        kept.append(g.iloc[k])
    d = pd.concat(kept)
    summ += [("dropped: cM order disagrees with Mo17 order", n_order), ("bins used", len(d))]
    d[["id", "lg", "cM", "chrom", "pos", "new_chrom", "new_pos", "strand", "aoff"]].rename(
        columns={"chrom": "b73_chrom", "pos": "b73_pos", "new_chrom": "mo17_chrom", "new_pos": "mo17_pos",
                 "aoff": "anchor_offset"}).to_csv(O / "markers_lifted.tsv", sep="\t", index=False)
    ev = []
    for c, g in d.groupby("lg", sort=False):
        g = g.sort_values("new_pos")
        for j, s, e in call_cos(g[lines].to_numpy(dtype=object), g.new_pos.to_numpy()):
            ev.append((c, s, e, lines[j]))
    ev = pd.DataFrame(ev, columns=["chrom", "start", "end", "line"])
    meioses = int(round(len(lines) * MEIOSES_PER_LINE))
    with open(O / "events.tsv", "w") as f:
        f.write(f"# meioses={meioses}\n")
        ev[["chrom", "start", "end"]].to_csv(f, sep="\t", index=False)
    ev.to_csv(O / "events_by_line.tsv", sep="\t", index=False)
    summ += [("crossovers called on B73 v2 (all bins, linkage-map order)", len(before)),
             ("crossovers called on Mo17 (events.tsv)", len(ev)), ("meioses (280 x 6.5)", meioses)]
    pd.DataFrame(summ, columns=["item", "n"]).to_csv(O / "lift_summary.tsv", sep="\t", index=False)
    # ---- lift-bias check
    pa = placed_all.rename(columns={"pos": "old_pos"}); pa["new_pos"] = pa.new_pos.astype(float)
    rows = []
    for c, (ps, pe, L) in cl.items():
        a = df[(df.lg == c) & (df.chrom == c)]
        # monotone placed set for interpolation (the kept, order-consistent markers)
        ref = d[d.lg == c].rename(columns={"pos": "old_pos"})[["old_pos", "new_pos"]].astype(float)
        ref = ref.sort_values("old_pos")
        est = np.where(a.new_pos.notna(), a.new_pos, interp(a.pos.to_numpy(), ref))
        ins = (est >= ps) & (est <= pe)
        plc = a.new_pos.notna().to_numpy()
        kept_ids = set(d[d.lg == c].id)
        kp = a.id.isin(kept_ids).to_numpy()
        b = before[before.chrom == c]
        bmid = interp(((b.start + b.end) / 2).to_numpy(), ref)
        bin_ = (bmid >= ps) & (bmid <= pe)
        e = ev[ev.chrom == c]; emid = (e.start + e.end) / 2; ein = (emid >= ps) & (emid <= pe)
        # B73 extent of the call: B73 positions of the kept markers at the call edges
        rin = ref[(ref.new_pos >= ps) & (ref.new_pos <= pe)]
        b73_call = (rin.old_pos.max() - rin.old_pos.min()) / 1e6 if len(rin) > 1 else np.nan
        b73_len = a.pos.max() / 1e6
        rows.append(dict(chrom=c, call_mb=round((pe - ps) / 1e6, 2), mo17_mb=round(L / 1e6, 2),
                         b73_call_extent_mb=round(b73_call, 2),
                         bins_in=int(ins.sum()), bins_out=int((~ins).sum()),
                         placed_in=int((plc & ins).sum()), placed_out=int((plc & ~ins).sum()),
                         used_in=int((kp & ins).sum()), used_out=int((kp & ~ins).sum()),
                         co_b73_in=int(bin_.sum()), co_b73_out=int((~bin_).sum()),
                         co_mo17_in=int(ein.sum()), co_mo17_out=int((~ein).sum())))
    t = pd.DataFrame(rows)
    tot = t.drop(columns="chrom").sum(); tot["chrom"] = "all"; t = pd.concat([t, tot.to_frame().T])
    for k in ("placed", "used"):
        t[f"{k}_rate_in"] = (t[f"{k}_in"] / t.bins_in).astype(float).round(3)
        t[f"{k}_rate_out"] = (t[f"{k}_out"] / t.bins_out).astype(float).round(3)
    t["co_kept_in"] = (t.co_mo17_in / t.co_b73_in).astype(float).round(3)
    t["co_kept_out"] = (t.co_mo17_out / t.co_b73_out).astype(float).round(3)
    t.to_csv(O / "lift_bias.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False)); print(t.to_string(index=False))
    kianian(cl)


def kianian(cl):
    import openpyxl
    wb = openpyxl.load_workbook(DL / "kianian_SD1.xlsx", read_only=True)
    rows = [r for r in list(wb.worksheets[0].iter_rows(values_only=True))[3:] if r[0] is not None]
    k = pd.DataFrame([r[:4] for r in rows], columns=["chrom", "pos", "cM_m", "cM_f"])
    k["chrom"] = k.chrom.astype(int).astype(str); k["pos"] = k.pos.astype(int)
    k["id"] = [f"k{i}" for i in range(len(k))]; k["cM"] = (k.cM_m.astype(float) + k.cM_f.astype(float)) / 2
    li, n_exact = lift(k[["id", "chrom", "pos"]], "kianian")
    k = k.join(li, on="id")
    s = [("Kianian2018 SNPs", len(k)), ("placed at the SNP itself", n_exact), ("placed (anchors +-10 kb)",
                                                                                int(k.new_pos.notna().sum()))]
    k = k[k.new_pos.notna() & (k.new_chrom == k.chrom)].copy(); k["new_pos"] = k.new_pos.astype(int)
    out, n_order, inout = [], 0, []
    for c, g in k.groupby("chrom", sort=False):
        g = g.sort_values("new_pos"); kk = lis_keep(g.cM.to_list()); n_order += len(g) - len(kk); g = g.iloc[kk]
        p, cm = g.new_pos.to_numpy(), g.cM.to_numpy()
        for i in range(len(g) - 1):
            if cm[i + 1] > cm[i]:
                out.append((c, p[i], p[i + 1], round((cm[i + 1] - cm[i]) / 100, 6)))
        if c in cl:
            ps, pe, L = cl[c]
            cin = np.interp(pe, p, cm) - np.interp(ps, p, cm)
            span = (min(pe, p[-1]) - max(ps, p[0])) / 1e6
            tot = cm[-1] - cm[0]; cov = (p[-1] - p[0]) / 1e6
            inout.append(dict(chrom=c, snps_used=len(g), call_mb_covered=round(span, 1), cM_in=round(cin, 1),
                              cM_total=round(tot, 1), cMMb_in=round(cin / span, 3),
                              cMMb_out=round((tot - cin) / (cov - span), 3),
                              share_cM_in=round(cin / tot, 3), share_len_in=round(span / cov, 3)))
    s += [("dropped: cM order disagrees with Mo17 order", n_order), ("SNPs used", len(k) - n_order)]
    with open(O / "genetic_map_kianian2018.tsv", "w") as f:
        f.write("# meioses=1\n")
        pd.DataFrame(out, columns=["chrom", "start", "end", "weight"]).to_csv(f, sep="\t", index=False)
    t = pd.DataFrame(inout)
    t.to_csv(O / "kianian_inout.tsv", sep="\t", index=False)
    pd.DataFrame(s, columns=["item", "n"]).to_csv(O / "kianian_summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(s).to_string(index=False)); print(t.to_string(index=False))
    print("median cM/Mb in / out:", t.cMMb_in.median(), t.cMMb_out.median())


if __name__ == "__main__":
    main()
