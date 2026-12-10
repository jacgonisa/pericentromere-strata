#!/usr/bin/env python3
"""Physcomitrium (Physcomitrella) patens crossovers on Phypa V3 (Ensembl Plants 60; scratch/ppatens/genome.fa,
chromosomes 1..27) for the recombination check of the pericentromere calls (Robin, via Jacob, 2026-12-10; brief
scratch/recomb/BRIEF.md).

Wanted: Lang D et al. (2018) Plant J 93:515-533, doi:10.1111/tpj.13801, GoldenGate SNP map (539 Gd x Vx progeny,
  4,220 mapped SNPs). BLOCKED on 2026-12-10: the per-SNP table is only in the Wiley Supporting Information
  (File S3 "JGI bead array SNP QC"); onlinelibrary.wiley.com returns 403 to automated access (article page and
  action/downloadSupplement); the paper is not in PMC / Europe PMC (hasSuppl = N); the accepted manuscripts on
  OSTI (1439140), White Rose (125770), eScholarship, HAL and UNIGE carry no supplements; the CoGe genome (gid 33928)
  has SNP-vs-Gransden VCFs and other tracks but no genetic-map / bead-array track; Stevenson et al. 2016 Plant Cell
  (same GoldenGate array) lists chromosome-12 markers only. Nothing on figshare/Zenodo/Dryad was found.

Used instead (fallback): Kamisugi Y, von Stackelberg M, Lang D, ... Cuming AC (2008) Plant J 56:855-866,
  doi:10.1111/j.1365-313X.2008.03637.x, PMC2667646 (supplements via Europe PMC:
  https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2667646/supplementaryFiles, zip 1,504,028 bytes).
  Population: 188 haploid F1 gametophyte lines from Gransden 2004 x Villersexel K3 (six spore capsules); each line is
  the product of one meiosis -> "# meioses=188". Genotypes (Appendix S2 = SD3.pdf): 1,299 markers (AFLP + 38 SSR),
  "a" = Gransden, "b" = Villersexel, "-" = missing.
  Anchors: AFLP candidate fragment sequences proposed by SCALPHunter on V1.1 scaffolds (Appendix S1 = SD2.pdf, 249
  sequences) aligned to V3 with minimap2 -x sr (primary, MAPQ >= 30, >= 80% of the fragment aligned; a marker with
  several candidates is kept only if all placed candidates fall on one chromosome within 1 Mb), and SSR markers
  (Table S1 = SD4.pdf primer pairs) placed by exact primer matching on V3 (both primers, product 50-2,000 bp, unique).
  This is a sequence-to-assembly placement, not a lift between assembly versions (V1.1 scaffold coordinates are not
  used).
Filters per V3 chromosome (markers in physical order; the marker's 2008 linkage group is not used to place it):
  1. Markers out of physical order / misplaced: iteratively drop the marker with the highest share of lines showing
     a singleton (genotype differs from both physical neighbours, which agree), while that share > 0.20 (an unlinked
     marker gives ~0.3-0.5; a correctly placed one gives ~r1*r2).
  2. Remaining singleton genotype flips (one marker disagreeing with both non-missing neighbours) set to missing.
  3. Crossover = switch of parental genotype between consecutive non-missing markers of a line; interval = the two
     markers' V3 positions.
Lift-bias check: the placement rate of anchor sequences is reported, and the density of placed markers inside vs
  outside each v2 call on V3 (no pre-lift V3 coordinates exist for the V1.1-scaffold markers) -> lift_bias.tsv.

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_ppatens.py          (download, place, events)
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_profile.py ppatens
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_ppatens.py --post   (edge table for README)
"""
import re, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
MM2 = "/home/jg2070/minimap2/minimap2"
REF = R / "scratch/recomb/refs/ppatens_kamisugi2008"
O = R / "results/recombination/ppatens"
NEW = R / "scratch/ppatens/genome.fa"
ZIP = REF / "supp.zip"
URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2667646/supplementaryFiles"
SP = "ppatens"
DROP_FRAC = 0.20
O.mkdir(parents=True, exist_ok=True); REF.mkdir(parents=True, exist_ok=True)


def sh(c):
    subprocess.run(c, shell=True, check=True)


def calls():
    c = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    return c[(c.species == SP) & (c.version == "v2")].drop_duplicates("chromosome")


def post():
    sizes = {l.split()[0]: int(l.split()[1]) for l in open(R / f"scratch/{SP}/chrom.sizes")}
    w = pd.read_csv(O / "co_windows.bed", sep="\t", header=None, names=["c", "s", "e", "v"], dtype={"c": str})
    ev = pd.read_csv(O / "events.tsv", sep="\t", comment="#", dtype={"chrom": str})
    mk = pd.read_csv(O / "markers_used.tsv", sep="\t", dtype={"chrom": str})
    cen = pd.read_csv(R / f"config/centromeres/{SP}.tsv", sep="\t", dtype={"chrom": str}).set_index("chrom")
    rows = []
    for k in calls().itertuples():
        c, s, e, L = k.chromosome, int(max(k.peri_start, 1)) - 1, int(k.peri_end), sizes[k.chromosome]
        g = w[w.c == c]; x = ev[ev.chrom == c]; mid = (x.start + x.end) / 2; m = mk[mk.chrom == c].pos
        r = dict(chrom=c, call_mb=f"{s/1e6:.2f}-{e/1e6:.2f}",
                 cen_mb=round((cen.loc[c].cen_start + cen.loc[c].cen_end) / 2e6, 2) if c in cen.index else np.nan,
                 markers=len(m), markers_in_call=int(((m >= s) & (m <= e)).sum()),
                 marker_span_mb=f"{m.min()/1e6:.2f}-{m.max()/1e6:.2f}" if len(m) else "",
                 n_co=len(x), n_co_mid_in_call=int(((mid >= s) & (mid <= e)).sum()),
                 cM_per_Mb_call=round(g[(g.s >= s) & (g.e <= e)].v.mean(), 2), cM_per_Mb_chrom=round(g.v.mean(), 2),
                 cM_per_Mb_marker_span=round(g[(g.s >= m.min()) & (g.e <= m.max())].v.mean(), 2) if len(m) > 1 else np.nan)
        if len(m) > 1:    # inside vs outside the call, both restricted to the span covered by markers
            sp = g[(g.s >= m.min()) & (g.e <= m.max())]; mid = (sp.s + sp.e) / 2; i = (mid >= s) & (mid <= e)
            r.update(span_mb_in_call=round(i.sum() * 0.1, 1), span_mb_out_call=round((~i).sum() * 0.1, 1),
                     cM_per_Mb_span_in=round(sp.v[i].mean(), 2) if i.any() else np.nan,
                     cM_per_Mb_span_out=round(sp.v[~i].mean(), 2) if (~i).any() else np.nan)
        rows.append(r)
    t = pd.DataFrame(rows); t.to_csv(O / "edges.tsv", sep="\t", index=False); print(t.to_string())
    b = t.dropna(subset=["cM_per_Mb_span_in", "cM_per_Mb_span_out"])
    print(f"chromosomes with markers both inside and outside the call: {len(b)}; median cM/Mb in {b.cM_per_Mb_span_in.median()}"
          f", out {b.cM_per_Mb_span_out.median()}; ratio median {(b.cM_per_Mb_span_in / b.cM_per_Mb_span_out).median():.3f}; "
          f"length-weighted in {np.average(b.cM_per_Mb_span_in, weights=b.span_mb_in_call):.2f}, "
          f"out {np.average(b.cM_per_Mb_span_out, weights=b.span_mb_out_call):.2f}")


if "--post" in sys.argv:
    post(); sys.exit()

# ---- download + text extraction
if not ZIP.exists():
    sh(f"curl -sSL -o {ZIP} '{URL}'")
assert ZIP.stat().st_size == 1504028, ZIP.stat().st_size
for f in ["SD2", "SD3", "SD4"]:
    t = REF / f"tpj0056-0855-{f}.txt"
    if not t.exists():
        sh(f"cd {REF} && unzip -o -q {ZIP} tpj0056-0855-{f}.pdf && pdftotext -layout tpj0056-0855-{f}.pdf {t.name}")

# ---- genotypes (Appendix S2)
geno, lg, cur, name = {}, {}, None, None
for l in open(REF / "tpj0056-0855-SD3.txt"):
    l = l.replace("\f", "")
    m = re.match(r"^LG(\d+):", l)
    if m:
        cur = int(m.group(1)); name = None; continue
    m = re.match(r"^(\S+)\s+\{\d+\}\s*;\s*\d+", l)
    if m:
        name = m.group(1); geno[name] = ""; lg[name] = cur; continue
    if name and l.strip() and re.match(r"^\s*[ab\- ]+$", l):
        geno[name] += l.replace(" ", "").strip()
NL = 188
bad = [k for k, v in geno.items() if len(v) != NL]
assert not bad, [(k, len(geno[k])) for k in bad[:5]]
G = pd.DataFrame({k: [{"a": 0.0, "b": 1.0}.get(x, np.nan) for x in v] for k, v in geno.items()})
n = {"markers_genotyped": G.shape[1], "lines": NL}

# ---- AFLP candidate sequences (Appendix S1)
recs, cur = [], None
for l in open(REF / "tpj0056-0855-SD2.txt"):
    l = l.replace("\f", "")
    l = l.strip()
    if l.startswith(">"):
        cur = [l[1:], ""]; recs.append(cur); continue
    s = re.match(r"^([ACGTNacgtn]+)", l)
    if cur is not None and s and not l.startswith("Linkage"):
        cur[1] += s.group(1).upper()
fa = O / "aflp_candidates.fa"
with open(fa, "w") as f:
    for i, (h, s) in enumerate(recs):
        f.write(f">{h}\n{s}\n")
paf = subprocess.run(f"{MM2} -x sr -c --secondary=no -t 6 {NEW} {fa} 2>/dev/null", shell=True, capture_output=True,
                     text=True, check=True).stdout
fa.unlink()
hits = {}
for l in paf.splitlines():
    f = l.split("\t")
    q, ql, qs, qe, t, ts, te, mq = f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8]), int(f[11])
    if q in hits:
        continue
    hits[q] = (t, (ts + te) // 2 + 1, mq, (qe - qs) / ql)
ok = {q: v for q, v in hits.items() if v[2] >= 30 and v[3] >= 0.8}
n["aflp_candidate_seqs"] = len(recs); n["aflp_seqs_placed"] = len(ok)
def mname_of(h):          # "EACMTC209G_416474_variation" / "EACMCC373G647226" / "ECGMGC448" -> genotyped name
    m = re.match(r"^([A-Z]{6}\d+[a-z]?)([GV]?)", h)
    for x in [m.group(1) + m.group(2), m.group(1) + "G", m.group(1) + "V"]:
        if x in G.columns:
            return x
    return m.group(1) + m.group(2)


cand = pd.DataFrame([(mname_of(h), *ok[h][:2]) for h, _ in recs if h in ok], columns=["marker", "chrom", "pos"])
anchors = []
for mname, g in cand.groupby("marker"):
    if g.chrom.nunique() == 1 and g.pos.max() - g.pos.min() <= 1e6:
        anchors.append((mname, g.chrom.iloc[0], int(g.pos.median()), "AFLP"))
n["aflp_markers_with_candidates"] = len({mname_of(h) for h, _ in recs})
n["aflp_markers_with_candidates_and_genotypes"] = len({mname_of(h) for h, _ in recs} & set(G.columns))
n["aflp_markers_placed_consistent"] = len(anchors)

# ---- SSR primer pairs (Table S1), exact matching on V3
ssr = []
for l in open(REF / "tpj0056-0855-SD4.txt"):
    l = l.replace("\f", "")
    m = re.match(r"^(SSR_\w+)\s+(\S+)\s+([ACGTacgt]+)\s+([ACGTacgt]+)\s+(\d+)", l)
    if m:
        ssr.append((m.group(1), m.group(3).upper(), m.group(4).upper()))
ssr = [x for x in dict((s[0] + s[1] + s[2], s) for s in ssr).values() if x[0] in G.columns]
seqs = {}
cname = None
with open(NEW) as f:
    buf = []
    for l in f:
        if l.startswith(">"):
            if cname: seqs[cname] = "".join(buf).upper()
            cname = l[1:].split()[0]; buf = []
        else:
            buf.append(l.strip())
    seqs[cname] = "".join(buf).upper()
seqs = {k: v for k, v in seqs.items() if k in {str(i) for i in range(1, 28)}}
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def finds(s, p):
    out, i = [], s.find(p)
    while i >= 0:
        out.append(i); i = s.find(p, i + 1)
    return out


ssr_pl = {}
for mname, p1, p2 in ssr:
    prods = []
    for c, s in seqs.items():
        for a, b in [(p1, rc(p2)), (p2, rc(p1))]:
            for i in finds(s, a):
                for j in finds(s[i:i + 2000], b):
                    if 50 <= j + len(b) <= 2000:
                        prods.append((c, i + (j + len(b)) // 2 + 1))
    if len(prods) == 1:
        ssr_pl.setdefault(mname, []).append(prods[0])
for mname, v in ssr_pl.items():
    if len({c for c, _ in v}) == 1:
        anchors.append((mname, v[0][0], v[0][1], "SSR"))
n["ssr_markers_genotyped_with_primers"] = len({x[0] for x in ssr}); n["ssr_markers_placed"] = len(ssr_pl)
A = pd.DataFrame(anchors, columns=["marker", "chrom", "pos", "type"])
A = A[A.marker.isin(G.columns)].drop_duplicates("marker")
A["lg2008"] = A.marker.map(lg)
n["markers_anchored_with_genotypes"] = len(A)

# ---- per chromosome: drop misplaced markers, call crossovers per line
used, events, dropped = [], [], []
for c, a in A.groupby("chrom"):
    a = a.sort_values("pos").reset_index(drop=True)
    while len(a) >= 3:
        X = G[a.marker].to_numpy()          # lines x markers
        fr = np.zeros(len(a))
        for i in range(len(a)):
            nb = [i - 1, i + 1] if 0 < i < len(a) - 1 else ([1, 2] if i == 0 else [i - 1, i - 2])
            x, p, q = X[:, i], X[:, nb[0]], X[:, nb[1]]
            inf = ~np.isnan(x) & ~np.isnan(p) & ~np.isnan(q)
            fr[i] = ((p == q) & (x != p) & inf).sum() / max(inf.sum(), 1)
        k = int(fr.argmax())
        if fr[k] <= DROP_FRAC:
            break
        dropped.append(dict(marker=a.marker[k], chrom=c, pos=a.pos[k], lg2008=a.lg2008[k], singleton_frac=round(fr[k], 3)))
        a = a.drop(index=k).reset_index(drop=True)
    if len(a) < 2:
        continue
    used.append(a)
    X = G[a.marker].to_numpy().copy()
    pos = a.pos.to_numpy()
    for li in range(NL):
        idx = np.where(~np.isnan(X[li]))[0]
        v = X[li, idx]
        flip = np.zeros(len(v), bool)
        for j in range(1, len(v) - 1):
            flip[j] = v[j - 1] == v[j + 1] != v[j]
        idx, v = idx[~flip], v[~flip]
        for j in range(1, len(v)):
            if v[j] != v[j - 1]:
                events.append((c, int(pos[idx[j - 1]]), int(pos[idx[j]]), li + 1))
U = pd.concat(used)
U.to_csv(O / "markers_used.tsv", sep="\t", index=False)
pd.DataFrame(dropped).to_csv(O / "markers_dropped.tsv", sep="\t", index=False)
ev = pd.DataFrame(events, columns=["chrom", "start", "end", "line"])
ev["chrom"] = ev.chrom.astype(str)
ev = ev.sort_values(["chrom", "start"], key=lambda s: s.map(lambda x: int(x)) if s.name == "chrom" else s)
with open(O / "events.tsv", "w") as f:
    f.write(f"# meioses={NL}\n")
    ev[["chrom", "start", "end"]].to_csv(f, sep="\t", index=False)
ev.to_csv(O / "events_by_line.tsv", sep="\t", index=False)
n.update(markers_dropped_out_of_order=len(dropped), markers_used=len(U), chromosomes_with_markers=U.chrom.nunique(),
         crossovers=len(ev), map_length_cM=round(len(ev) / NL * 100, 1))
pd.DataFrame([n]).T.to_csv(O / "lift_summary.tsv", sep="\t", header=False)

# ---- marker-density check inside vs outside the calls
sizes = {l.split()[0]: int(l.split()[1]) for l in open(R / f"scratch/{SP}/chrom.sizes")}
rows = []
for k in calls().itertuples():
    c = k.chromosome; s, e = max(k.peri_start, 1), k.peri_end; L = sizes[c]
    for lab, d in [("anchored", A), ("used", U)]:
        p = d[d.chrom == c].pos; i = ((p >= s) & (p <= e)).sum()
        rows.append(dict(chrom=c, set=lab, n=len(p), n_in_call=int(i),
                         per_mb_in=round(i / ((e - s) / 1e6), 3), per_mb_out=round((len(p) - i) / ((L - (e - s)) / 1e6), 3)))
lb = pd.DataFrame(rows); lb.to_csv(O / "lift_bias.tsv", sep="\t", index=False)
tot = lb.groupby("set")[["n", "n_in_call"]].sum()
callmb = sum(k.peri_end - max(k.peri_start, 1) for k in calls().itertuples()) / 1e6
print(pd.Series(n).to_string()); print(tot); print("call Mb", round(callmb, 1), "genome Mb", round(sum(sizes.values()) / 1e6, 1))
