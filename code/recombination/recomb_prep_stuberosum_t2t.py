#!/usr/bin/env python3
"""Potato crossovers on the Desiree hap2 T2T assembly (GCA_049996055.1; scratch/stuberosum_t2t/genome.fa, chromosomes
1..12) for the recombination check of the pericentromere calls (Robin, via Jacob, 2026-12-10; brief
scratch/recomb/BRIEF.md).

Sources tried first (not usable without re-genotyping):
  - Jiang X et al. 2023 Hortic Res 10:uhad079, doi:10.1093/hr/uhad079 (PMC10261879; 2,163 F2, 41,945 COs, DM v6.1):
    the only supplement (web_material_uhad079.zip = Supplementary figures.docx + Supplementary tables.docx) has
    summary tables only (Table S2 = per-chromosome counts of the 3,140 Upotato 1 COs); no crossover coordinates.
    Reads PRJNA904517: 2,164 runs, 8.17 Tbases, 2.90 TB fastq.gz (ENA filereport, 2026-12-10).
  - Marand AP et al. 2017 Genome Biol 18:203, doi:10.1186/s13059-017-1326-8 (PMC5663088): supplements are a figure
    PDF and a table PDF (primers, enrichment tests); no crossover coordinates. Reads PRJNA356643, PRJNA335820.
  - Clot CR et al. 2024 Potato Research, doi:10.1007/s11540-023-09627-7 (1,536 skim-sequenced diploids, DM v6.1):
    the two ESM files are PDFs (figures, text on the crumpled mutant); the article page is behind a login redirect.
Used instead (events.tsv):
  Endelman JB & Jansky SH 2016 Theor Appl Genet 129:935, doi:10.1007/s00122-016-2673-7, ESM 3
  (122_2016_2673_MOESM3_ESM.xlsx, sheet SupplementalFile2_newmap.csv): F2 of DM1-3 x M6 (S7 inbred of S. chacoense),
  one selfed F1, 178 F2 plants x 2,264 SolCAP SNPs, genotypes 0/1/2, DM v4.03 chromosome/position, linkage
  chromosome and cM. Crossovers are called per plant: per chromosome, markers in physical order on Desiree hap2,
  missing calls skipped, singleton genotype flips removed; a dosage change of 1 between consecutive markers = one
  crossover, of 2 = two crossovers (one per homolog) in the same interval. F2 = 2 meioses per plant ("# meioses").
  DM v4.03 = the local copy of Ensembl SolTub_3.0 (scratch/stuberosum_t2t/ref_genome.fa, chromosome "00" = the
  paper's chromosome 0); checked: 51 of 60 random markers have their SolCAP context sequence (Felcher et al. 2012
  PLoS One Table S1) exactly at the stated position (the rest differ at a flanking SNP or are on chr0).
Lift: DM v4.03 -> Desiree hap2 with scripts/recomb_lift.py (+-250 bp, minimap2 -x sr, MAPQ >= 30, >= 80% aligned).
  Each SNP is lifted from anchors at offsets 0, +-1, 2, 3, 5, 10 kb; the anchors are converted to an implied SNP
  position, those > 100 kb from the median implied position are discarded and the one nearest the SNP is used.
  No --chrom-map (chr0 markers are assigned to chromosomes by linkage), instead a marker is kept only if it lands on
  its linkage chromosome. Markers whose cM order disagrees with their Desiree order are dropped (per chromosome, the
  longest run with non-decreasing cM in physical order is kept). Counts in lift_summary.tsv.
Lift-bias check (lift_bias.tsv): as for maize (scripts/recomb_prep_zmays_t2t.py): markers and crossovers inside vs
  outside the v2 call on Desiree, unplaced markers and crossovers called on DM v4.03 (all markers, linkage order)
  classified by linear interpolation of their DM position between kept markers (chr0 markers left out).

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_stuberosum_t2t.py
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_profile.py stuberosum_t2t
"""
import bisect, subprocess
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
PY = "/home/jg2070/miniforge3/bin/python3"
SP = "stuberosum_t2t"
W = R / "scratch/recomb/work_potato"; DL = R / "scratch/recomb/dl_potato"
O = R / f"results/recombination/{SP}"
NEW = R / f"scratch/{SP}/genome.fa"; OLD = R / f"scratch/{SP}/ref_genome.fa"     # Ensembl SolTub_3.0 = DM v4.03
for d in (W, DL, O):
    d.mkdir(parents=True, exist_ok=True)
URL = "https://static-content.springer.com/esm/art%3A10.1007%2Fs00122-016-2673-7/MediaObjects/122_2016_2673_MOESM3_ESM.xlsx"
OFFS = [0, 1000, -1000, 2000, -2000, 3000, -3000, 5000, -5000, 10000, -10000]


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


def call_cos(G, pos):
    """G: markers x plants, dosage 0/1/2 or nan; returns (plant, start, end) per crossover."""
    ev = []
    for j in range(G.shape[1]):
        g = G[:, j]; ok = ~np.isnan(g); idx = np.flatnonzero(ok); s = g[ok]
        if len(s) < 2:
            continue
        keep = np.ones(len(s), bool)
        for i in range(1, len(s) - 1):
            if s[i - 1] == s[i + 1] != s[i]:
                keep[i] = False
        idx, s = idx[keep], s[keep]
        for i in np.flatnonzero(s[1:] != s[:-1]):
            a, b = idx[i], idx[i + 1]
            for _ in range(int(abs(s[i + 1] - s[i]))):
                ev.append((j, min(pos[a], pos[b]), max(pos[a], pos[b])))
    return ev


def main():
    f = DL / "endelman2016_ESM3.xlsx"
    if not f.exists():
        sh(f"curl -sL -A Mozilla/5.0 -o {f} '{URL}'")      # 1,559,600 bytes
    import openpyxl
    rows = list(openpyxl.load_workbook(f, read_only=True).worksheets[0].iter_rows(values_only=True))
    plants = [str(x) for x in rows[0][5:]]
    df = pd.DataFrame(rows[1:], columns=["id", "dm_chrom", "dm_pos", "lg", "cM"] + plants)
    df["chrom"] = df.dm_chrom.astype(int).map(lambda c: "00" if c == 0 else str(c))
    df["pos"] = df.dm_pos.astype(int); df["lg"] = df.lg.astype(int).astype(str); df["cM"] = df.cM.astype(float)
    G = df[plants].apply(pd.to_numeric, errors="coerce")
    summ = [("Endelman2016 SNPs", len(df)), ("F2 plants", len(plants)), ("of them on DM v4.03 chr0", int((df.chrom == "00").sum()))]
    # ---- lift
    out = W / "anchors_lifted.tsv"
    if not out.exists():
        L = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
        a = [(r.chrom, r.pos + o, r.id, o) for r in df.itertuples() for o in OFFS if 1 <= r.pos + o <= L[r.chrom]]
        pd.DataFrame(a, columns=["chrom", "pos", "id", "offset"]).to_csv(W / "anchors.tsv", sep="\t", index=False)
        sh(f"{PY} {R}/scripts/recomb_lift.py --old {OLD} --new {NEW} --in {W}/anchors.tsv --out {out} --threads 6 "
           f"2> {O}/lift.log")
    l = pd.read_csv(out, sep="\t", dtype={"chrom": str, "new_chrom": str, "id": str})
    summ.append(("placed at the SNP itself (offset 0, any chromosome)", int((l.offset == 0).sum())))
    l = l.merge(df[["id", "lg"]], on="id"); l = l[l.new_chrom == l.lg].copy()
    l["impl"] = np.where(l.strand == "+", l.new_pos - l.offset, l.new_pos + l.offset)
    l["med"] = l.groupby("id").impl.transform("median"); l = l[(l.impl - l.med).abs() <= 100_000].copy()
    l["aoff"] = l.offset.abs()
    b = l.sort_values(["id", "aoff"]).groupby("id").head(1).set_index("id")[["impl", "strand", "aoff"]]
    df = df.join(b.rename(columns={"impl": "new_pos"}), on="id")
    summ.append(("placed on the linkage chromosome (anchors +-10 kb)", int(df.new_pos.notna().sum())))
    # ---- crossovers on DM v4.03 in linkage order (all markers)
    before = []
    for c, g in df[df.chrom == df.lg].groupby("lg", sort=False):      # chr0 / other-chromosome SNPs left out
        g = g.sort_values("cM", kind="stable")
        for j, s, e in call_cos(G.loc[g.index].to_numpy(float), g.pos.to_numpy()):
            before.append((c, j, s, e))
    before = pd.DataFrame(before, columns=["chrom", "plant", "start", "end"])
    # ---- filter + crossovers on Desiree
    d = df[df.new_pos.notna()].copy(); d["new_pos"] = d.new_pos.astype(int)
    kept, n_order = [], 0
    for c, g in d.groupby("lg", sort=False):
        g = g.sort_values("new_pos"); k = lis_keep(g.cM.to_list()); n_order += len(g) - len(k); kept.append(g.iloc[k])
    d = pd.concat(kept)
    summ += [("dropped: unplaced", int(df.new_pos.isna().sum())),
             ("dropped: cM order disagrees with Desiree order", n_order), ("SNPs used", len(d))]
    d[["id", "lg", "cM", "chrom", "pos", "new_pos", "strand", "aoff"]].rename(
        columns={"chrom": "dm403_chrom", "pos": "dm403_pos", "lg": "chrom", "new_pos": "desiree_pos",
                 "aoff": "anchor_offset"}).to_csv(O / "markers_lifted.tsv", sep="\t", index=False)
    ev = []
    for c, g in d.groupby("lg", sort=False):
        g = g.sort_values("new_pos")
        for j, s, e in call_cos(G.loc[g.index].to_numpy(float), g.new_pos.to_numpy()):
            ev.append((c, s, e, plants[j]))
    ev = pd.DataFrame(ev, columns=["chrom", "start", "end", "plant"])
    meioses = 2 * len(plants)
    with open(O / "events.tsv", "w") as fh:
        fh.write(f"# meioses={meioses}\n"); ev[["chrom", "start", "end"]].to_csv(fh, sep="\t", index=False)
    ev.to_csv(O / "events_by_plant.tsv", sep="\t", index=False)
    summ += [("crossovers called on DM v4.03 (SNPs on their own DM chromosome, linkage order)", len(before)),
             ("crossovers called on Desiree hap2 (events.tsv)", len(ev)), ("meioses (2 per F2)", meioses)]
    pd.DataFrame(summ, columns=["item", "n"]).to_csv(O / "lift_summary.tsv", sep="\t", index=False)
    # ---- lift-bias check
    cl = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    cl = cl[(cl.species == SP) & (cl.version == "v2")]
    rows = []
    for r in cl.itertuples():
        c, ps, pe = r.chromosome, r.peri_start, r.peri_end
        a = df[(df.lg == c) & (df.chrom == c)]                       # chr0 markers left out
        ref = d[(d.lg == c) & (d.chrom == c)].sort_values("pos")
        est = np.where(a.new_pos.notna(), a.new_pos, np.interp(a.pos, ref.pos, ref.new_pos))
        ins = (est >= ps) & (est <= pe); plc = a.new_pos.notna().to_numpy(); kp = a.id.isin(set(d.id)).to_numpy()
        bb = before[before.chrom == c]
        bin_ = np.interp((bb.start + bb.end) / 2, ref.pos, ref.new_pos); bin_ = (bin_ >= ps) & (bin_ <= pe)
        e = ev[ev.chrom == c]; em = (e.start + e.end) / 2; ein = (em >= ps) & (em <= pe)
        rows.append(dict(chrom=c, call_mb=round((pe - ps) / 1e6, 2), snps_in=int(ins.sum()), snps_out=int((~ins).sum()),
                         placed_in=int((plc & ins).sum()), placed_out=int((plc & ~ins).sum()),
                         used_in=int((kp & ins).sum()), used_out=int((kp & ~ins).sum()),
                         co_dm_in=int(bin_.sum()), co_dm_out=int((~bin_).sum()),
                         co_desiree_in=int(ein.sum()), co_desiree_out=int((~ein).sum())))
    t = pd.DataFrame(rows); tot = t.drop(columns="chrom").sum(); tot["chrom"] = "all"; t = pd.concat([t, tot.to_frame().T]).reset_index(drop=True)
    num = t.columns.drop("chrom"); t[num] = t[num].astype(float)
    for k in ("placed", "used"):
        t[f"{k}_rate_in"] = (t[f"{k}_in"] / t.snps_in).astype(float).round(3)
        t[f"{k}_rate_out"] = (t[f"{k}_out"] / t.snps_out).astype(float).round(3)
    t["co_ratio_in"] = (t.co_desiree_in / t.co_dm_in.replace(0, np.nan)).round(3)
    t["co_ratio_out"] = (t.co_desiree_out / t.co_dm_out.replace(0, np.nan)).round(3)
    t.to_csv(O / "lift_bias.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False)); print(t.to_string(index=False))


if __name__ == "__main__":
    main()
