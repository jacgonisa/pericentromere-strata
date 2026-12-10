#!/usr/bin/env python3
"""Col x Ler F2 crossovers on Col-CEN v1.2 (scratch/athaliana/genome.fa) for the recombination check of the
pericentromere calls (Robin, via Jacob, 2026-12-10; brief scratch/recomb/BRIEF.md).

events.tsv (used by scripts/recomb_profile.py athaliana):
  Lian Q et al. 2022 Nat Commun 13:3828, doi:10.1038/s41467-022-31509-8, Supplementary Data 5 (MOESM8, sheet S5):
  13,208 crossovers re-called from the Rowan et al. 2019 Col x Ler F2 short reads (ArrayExpress E-MTAB-8165), one row
  per crossover with sample ID (1,576 F2 plants -> 3,152 meioses; plants without any crossover are not listed, which
  undercounts meioses negligibly). Coordinates TAIR10. Each crossover = [Breakpoint_Start_Pos, Breakpoint_Stop_Pos].
Second check (README only):
  Rowan BA et al. 2019 Genetics 213:771, doi:10.1534/genetics.119.302406, File S2 (figshare 17431223, FileS2r1.csv):
  17,077 crossovers (block1.end.pos .. block2.start.pos), TAIR10, no sample IDs (so no meiosis count).
Zones: Fernandes J et al. 2024 Genome Biol 25:30, doi:10.1186/s13059-024-03163-4, Table S1 (MOESM2): Col-0 LRZ/NRZ
  edges on the Col-CEN build t2t-col.20210610 (not public: not in github.com/schatzlab/Col-CEN, whose only build is
  v1.2, nor in Zenodo 10.5281/zenodo.10429614, which is code only). Edges are at 100-kb resolution, so they are
  written as given (see README for the build-offset reasoning) -> fernandes_zones.bed.
Not available: Naish et al. 2021 Science (2,080 Col-CEN-native F2 crossovers) - not deposited (PMC10164409
  supplement is methods only; Col-CEN GitHub has no crossover file).

Lift: TAIR10 (Ensembl Plants release 60 toplevel FASTA; chromosomes 1..5 -> Chr1..Chr5) to Col-CEN v1.2 with
scripts/recomb_lift.py (+-250 bp flanks, minimap2 -x sr, MAPQ >= 30, >= 80% flank aligned, same chromosome).
Each breakpoint end is lifted separately. A crossover is kept if both ends are placed, they keep their order (new
start <= new end) and the new interval is not more than 2x the old width + 10 kb (stretched = straddles an
assembly difference). Dropped crossovers are counted in lift_summary.tsv.

Lift-bias check: the v2 call edges are carried onto TAIR10 by interpolating between the nearest placed breakpoints
(old_pos, new_pos pairs from the lift itself); placement rate and breakpoint density inside vs outside the call are
then compared on TAIR10 (before lift) and on Col-CEN (after lift) -> lift_bias.tsv.

  usage: /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_athaliana.py          (download, lift, events.tsv)
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_profile.py athaliana
         /home/jg2070/miniforge3/bin/python3 scripts/recomb_prep_athaliana.py --post   (README numbers)
"""
import subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
PY = "/home/jg2070/miniforge3/bin/python3"
REF = R / "scratch/recomb/refs"
DL = REF / "dl_ath"
O = R / "results/recombination/athaliana"
NEW = R / "scratch/athaliana/genome.fa"
OLD = REF / "tair10/TAIR10.fa"
O.mkdir(parents=True, exist_ok=True); DL.mkdir(parents=True, exist_ok=True); OLD.parent.mkdir(parents=True, exist_ok=True)
URLS = {  # file: (url, md5)
    "lian_MOESM8.xlsx": ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-31509-8/MediaObjects/"
                         "41467_2022_31509_MOESM8_ESM.xlsx", "fe9fddeb521b08ad2a536049c323a9cb"),
    "rowan_FileS2.csv": ("https://ndownloader.figshare.com/files/17431223", "38a97941053b83e7102202e62cb3661a"),
    "fernandes_S1.csv": ("https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-024-03163-4/MediaObjects/"
                         "13059_2024_3163_MOESM2_ESM.csv", "a72a79a99174025b678c232e7000a2f3"),
}
TAIR_URL = ("https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/fasta/arabidopsis_thaliana/dna/"
            "Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz")   # 36,462,703 bytes gz; 121,662,600 bytes unzipped


def sh(c):
    subprocess.run(c, shell=True, check=True)


# ---- post (run after scripts/recomb_profile.py athaliana): numbers for the README -> post_summary.tsv, edges.tsv
def post():
    sizes = {l.split()[0]: int(l.split()[1]) for l in open(R / "scratch/athaliana/chrom.sizes")}
    cl = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    cl = cl[(cl.species == "athaliana") & (cl.version == "v2")].drop_duplicates("chromosome").set_index("chromosome")
    cc = pd.read_csv(O / "compare_chrom.tsv", sep="\t").set_index("chrom")
    z = pd.read_csv(O / "fernandes_zones.bed", sep="\t", comment="#", header=None, names=["c", "s", "e", "n"])
    w = pd.read_csv(O / "co_windows.bed", sep="\t", header=None, names=["c", "s", "e", "v"])
    ro = pd.read_csv(O / "events_rowan2019.tsv", sep="\t")
    li = pd.read_csv(O / "events.tsv", sep="\t", comment="#")

    def jac(a, b):
        i = max(0, min(a[1], b[1]) - max(a[0], b[0])); return i / ((a[1] - a[0]) + (b[1] - b[0]) - i)

    def inout(ev, c, s, e):
        m = (ev.chrom == c); mid = (ev.start[m] + ev.end[m]) / 2
        i = ((mid >= s) & (mid <= e)).sum(); L = sizes[c]
        return (i / (e - s)) / ((m.sum() - i) / (L - (e - s)))

    rows, edges = [], []
    for c in cl.index:
        call = (int(max(cl.loc[c, "peri_start"], 1)) - 1, int(cl.loc[c, "peri_end"]))
        lrz = tuple(z[(z.c == c) & (z.n == "LRZ_span")][["s", "e"]].iloc[0])
        nrz = tuple(z[(z.c == c) & (z.n == "NRZ_span")][["s", "e"]].iloc[0])
        lrr = (cc.loc[c, "lrr_start_mb"] * 1e6, cc.loc[c, "lrr_end_mb"] * 1e6)
        rows.append(dict(chrom=c, call_mb=f"{call[0]/1e6:.2f}-{call[1]/1e6:.2f}",
                         fernandes_LRZ_mb=f"{lrz[0]/1e6:.2f}-{lrz[1]/1e6:.2f}",
                         fernandes_NRZ_mb=f"{nrz[0]/1e6:.2f}-{nrz[1]/1e6:.2f}",
                         our_LRR_mb=f"{lrr[0]/1e6:.2f}-{lrr[1]/1e6:.2f}",
                         jaccard_call_LRZ=round(jac(call, lrz), 3), jaccard_call_NRZ=round(jac(call, nrz), 3),
                         jaccard_LRR_LRZ=round(jac(lrr, lrz), 3),
                         in_out_lian=round(inout(li, c, *call), 3), in_out_rowan=round(inout(ro, c, *call), 3)))
        # crossover density (cM/Mb) in the 2 Mb just outside / just inside each call edge, and inside the LRR
        g = w[w.c == c]
        for side, x, sgn in [("left", call[0], -1), ("right", call[1], 1)]:
            if x <= 1 or x >= sizes[c] - 1:
                continue
            out_ = g[(g.s >= min(x, x + sgn * 2e6)) & (g.e <= max(x, x + sgn * 2e6))].v.mean()
            in_ = g[(g.s >= min(x, x - sgn * 2e6)) & (g.e <= max(x, x - sgn * 2e6))].v.mean()
            edges.append(dict(chrom=c, edge=side, edge_mb=round(x / 1e6, 2), cMMb_2Mb_outside=round(out_, 2),
                              cMMb_2Mb_inside=round(in_, 2),
                              cMMb_LRR=round(g[(g.s >= lrr[0]) & (g.e <= lrr[1])].v.mean(), 2),
                              cMMb_chrom=round(g.v.mean(), 2)))
    pd.DataFrame(rows).to_csv(O / "post_summary.tsv", sep="\t", index=False)
    pd.DataFrame(edges).to_csv(O / "edges.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string()); print(pd.DataFrame(edges).to_string())


def edge_profile(step=1):
    """density in STEP-Mb bins from -6 to +6 steps across each internal call edge (negative = outside the call)
    -> edge_profile.tsv (one row per edge, plus the median)"""
    w = pd.read_csv(O / "co_windows.bed", sep="\t", header=None, names=["c", "s", "e", "v"], dtype={"c": str})
    cl = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
    cl = cl[(cl.species == "athaliana") & (cl.version == "v2")].drop_duplicates("chromosome")
    sizes = w.groupby("c").e.max(); K = np.arange(-6, 6); tab = {}
    for r in cl.itertuples():
        g = w[w.c == r.chromosome]; mid = (g.s + g.e) / 2
        for side, x, sgn in [("L", max(r.peri_start, 1) - 1, 1), ("R", r.peri_end, -1)]:
            if x <= 1 or x >= sizes[r.chromosome] - 1:
                continue
            d = (mid - x) * sgn / 1e6
            tab[f"{r.chromosome}{side}"] = [g.v[(d >= k * step) & (d < (k + 1) * step)].mean() for k in K]
    t = pd.DataFrame(tab, index=[f"{k * step:+d}Mb" for k in K]).T
    t.loc["median"] = t.median()
    t.round(2).to_csv(O / "edge_profile.tsv", sep="\t", index_label="edge")


if "--post" in sys.argv:
    post(); edge_profile(); sys.exit()

for f, (u, md5) in URLS.items():
    p = DL / f
    if not p.exists():
        sh(f"curl -sSL -o {p} '{u}'")
    got = subprocess.run(["md5sum", str(p)], capture_output=True, text=True).stdout.split()[0]
    assert got == md5, (f, got)
if not OLD.exists():
    sh(f"curl -sSL '{TAIR_URL}' | gunzip -c > {OLD}")

cmap = O / "chrom_map.tsv"
cmap.write_text("".join(f"{i}\tChr{i}\n" for i in range(1, 6)))


def lift(pos, tag):
    """pos: DataFrame chrom (TAIR10 1..5), pos, id, end ('s'/'e'). Returns lifted rows."""
    inp, out = O / f"lift_in_{tag}.tsv", O / f"lift_out_{tag}.tsv"
    pos.to_csv(inp, sep="\t", index=False)
    r = subprocess.run([PY, str(R / "scripts/recomb_lift.py"), "--old", str(OLD), "--new", str(NEW), "--in", str(inp),
                        "--out", str(out), "--threads", "6", "--chrom-map", str(cmap)], capture_output=True, text=True)
    sys.stderr.write(r.stderr); r.check_returncode()
    (O / f"lift_{tag}.log").write_text(r.stderr.strip().splitlines()[-1] + "\n")
    lo = pd.read_csv(out, sep="\t", dtype={"chrom": str})
    inp.unlink(); out.unlink()
    return lo


def pair(co, lo):
    """co: id, chrom, s, e (old). lo: lifted ends. -> kept crossovers on the new assembly + drop counts."""
    s = lo[lo.end == "s"].set_index("id"); e = lo[lo.end == "e"].set_index("id")
    m = co.set_index("id").join(s[["new_chrom", "new_pos"]].rename(columns={"new_chrom": "cs", "new_pos": "ns"})) \
          .join(e[["new_chrom", "new_pos"]].rename(columns={"new_chrom": "ce", "new_pos": "ne"}))
    n = {"in": len(m)}
    m = m[m["ns"].notna() & m["ne"].notna()]; n["both_ends_placed"] = len(m)
    m = m[m["ns"] <= m["ne"]]; n["order_kept"] = len(m)
    m = m[(m["ne"] - m["ns"]) <= 2 * (m["e"] - m["s"]) + 10000]; n["width_ok"] = len(m)
    m = m.astype({"ns": int, "ne": int})
    return m, n


# ---- Lian 2022 F2 (events.tsv)
li = pd.read_excel(DL / "lian_MOESM8.xlsx", sheet_name="S5")
li["chrom"] = li.Chromosome.str.replace("Chr", "")
li["id"] = [f"L{i}" for i in range(len(li))]
li = li.rename(columns={"Breakpoint_Start_Pos": "s", "Breakpoint_Stop_Pos": "e"})
n_plants = li.Sample.nunique()
pos = pd.concat([li[["chrom", "s", "id"]].rename(columns={"s": "pos"}).assign(end="s"),
                 li[["chrom", "e", "id"]].rename(columns={"e": "pos"}).assign(end="e")])
lo_li = lift(pos, "lian")
ev, n_li = pair(li[["id", "chrom", "s", "e"]], lo_li)
with open(O / "events.tsv", "w") as f:
    f.write(f"# meioses={2 * n_plants}\n")
    ev[["cs", "ns", "ne"]].rename(columns={"cs": "chrom", "ns": "start", "ne": "end"}) \
        .sort_values(["chrom", "start"]).to_csv(f, sep="\t", index=False)

# ---- Rowan 2019 F2 (second check)
ro = pd.read_csv(DL / "rowan_FileS2.csv")
ro = ro.rename(columns={"chr": "chrom", "block1.end.pos": "s", "block2.start.pos": "e"})
ro["chrom"] = ro.chrom.astype(str); ro["id"] = [f"R{i}" for i in range(len(ro))]
pos = pd.concat([ro[["chrom", "s", "id"]].rename(columns={"s": "pos"}).assign(end="s"),
                 ro[["chrom", "e", "id"]].rename(columns={"e": "pos"}).assign(end="e")])
lo_ro = lift(pos, "rowan")
ev_ro, n_ro = pair(ro[["id", "chrom", "s", "e"]], lo_ro)
ev_ro[["cs", "ns", "ne"]].rename(columns={"cs": "chrom", "ns": "start", "ne": "end"}) \
    .sort_values(["chrom", "start"]).to_csv(O / "events_rowan2019.tsv", sep="\t", index=False)

pd.DataFrame([dict(dataset="Lian2022_F2", plants=n_plants, meioses=2 * n_plants, **n_li),
              dict(dataset="Rowan2019_F2", plants=np.nan, meioses=np.nan, **n_ro)]) \
    .to_csv(O / "lift_summary.tsv", sep="\t", index=False)

# ---- lift-bias check: call edges onto TAIR10 by interpolation on the placed breakpoints
calls = pd.read_csv(R / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
calls = calls[(calls.species == "athaliana") & (calls.version == "v2")].drop_duplicates("chromosome")
sizes_old = {l.split()[0]: int(l.split()[1]) for l in open(str(OLD) + ".fai")}
sizes_new = {l.split()[0]: int(l.split()[1]) for l in open(R / "scratch/athaliana/chrom.sizes")}
allpos = pd.concat([lo_li, lo_ro])
rows = []
for c in calls.itertuples():
    oc = c.chromosome.replace("Chr", "")
    p = allpos[(allpos.new_chrom == c.chromosome) & (allpos.strand == "+")].sort_values("new_pos")
    ps, pe = int(max(c.peri_start, 1)), int(c.peri_end)
    o_s = 1 if ps <= 1 else float(np.interp(ps, p.new_pos, p.pos))
    o_e = float(np.interp(pe, p.new_pos, p.pos))
    for name, lo, inside_old, inside_new in [
            ("Lian2022_F2", lo_li, None, None), ("Rowan2019_F2", lo_ro, None, None)]:
        src = li if name.startswith("Lian") else ro
        old = pd.concat([src[["chrom", "s", "id"]].rename(columns={"s": "pos"}).assign(end="s"),
                         src[["chrom", "e", "id"]].rename(columns={"e": "pos"}).assign(end="e")])
        old = old[old.chrom == oc]
        old_in = (old.pos >= o_s) & (old.pos <= o_e)
        placed = old.set_index(["id", "end"]).index.isin(lo[lo.chrom == oc].set_index(["id", "end"]).index)
        new = lo[lo.new_chrom == c.chromosome]
        new_in = (new.new_pos >= ps) & (new.new_pos <= pe)
        L_old_in, L_old = o_e - o_s + 1, sizes_old[oc]
        L_new_in, L_new = pe - ps + 1, sizes_new[c.chromosome]
        rows.append(dict(
            dataset=name, chrom=c.chromosome, call_new=f"{ps}-{int(pe)}", call_old_tair10=f"{int(o_s)}-{int(o_e)}",
            ends_in_old=int(old_in.sum()), ends_out_old=int((~old_in).sum()),
            placed_frac_in=round(placed[old_in.to_numpy()].mean(), 4),
            placed_frac_out=round(placed[~old_in.to_numpy()].mean(), 4),
            dens_ratio_in_out_old=round((old_in.sum() / L_old_in) / ((~old_in).sum() / (L_old - L_old_in)), 4),
            dens_ratio_in_out_new=round((new_in.sum() / L_new_in) / ((~new_in).sum() / (L_new - L_new_in)), 4)))
pd.DataFrame(rows).to_csv(O / "lift_bias.tsv", sep="\t", index=False)

# ---- Fernandes 2024 Table S1 zones (Col-0 rows), written as given (0-based BED)
fz = pd.read_csv(DL / "fernandes_S1.csv", skipinitialspace=True)
fz.columns = [x.strip() for x in fz.columns]
fz = fz[fz.Accession == "Col-0"].copy()
for k in fz.columns[2:]:
    fz[k] = fz[k].astype(int)
with open(O / "fernandes_zones.bed", "w") as f:
    f.write("# Fernandes et al. 2024 Genome Biol Table S1, Col-0, coordinates as given on Col-CEN t2t-col.20210610"
            " (100-kb resolution; not lifted, see README)\n")
    for r in fz.itertuples():
        c = r.Chr
        z = [("LRZ_left", r._4, r._5 - 1), ("NRZ_left", r._5, r._6 - 1), ("CEN178", r._6, r._7),
             ("NRZ_right", r._7 + 1, r._8 - 1), ("LRZ_right", r._8, r._9 - 1),
             ("LRZ_span", r._4, r._9 - 1), ("NRZ_span", r._5, r._8 - 1)]
        for name, s, e in z:
            f.write(f"{c}\t{int(s) - 1}\t{int(e)}\t{name}\n")
print(pd.read_csv(O / "lift_summary.tsv", sep="\t").to_string())
print(pd.read_csv(O / "lift_bias.tsv", sep="\t").to_string())

