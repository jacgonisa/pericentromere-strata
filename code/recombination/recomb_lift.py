#!/usr/bin/env python3
"""Move point positions (crossover breakpoints, marker SNPs) from an older assembly onto ours by aligning the
sequence around each position. Used for the recombination check of the pericentromere calls (Robin, via Jacob,
2026-12-10: "retrieve as many crossover and genetic maps as possible").

For each position, the +-FLANK bp of the old assembly are aligned to the new one with minimap2 (-x sr, primary
hits only; -I 64G so that genomes over 8 Gb, e.g. wheat, are indexed in one part and MAPQ stays genome-wide); a position is kept if its flank aligns with MAPQ >= MINQ over >= MINCOV of its length, and is placed
at the aligned base opposite the original position (walking the cs tag, so indels are handled).

  usage: scripts/recomb_lift.py --old OLD.fa --new NEW.fa --in POS.tsv --out LIFTED.tsv
                                [--flank 250] [--minq 30] [--mincov 0.8] [--threads 8]
                                [--chrom-map OLD2NEW.tsv]   two columns old_chrom new_chrom; hits on another
                                                            chromosome are then dropped (counted in the log)
  POS.tsv: tab-separated with a header, columns chrom, pos (1-based) and any others (carried through).
  out: the input columns + new_chrom, new_pos, mapq, strand; unplaced rows are left out and counted on stderr.
"""
import argparse, os, re, subprocess, sys, tempfile
import pandas as pd

BIN = "/home/jg2070/miniforge3/envs/teltrack/bin"
MM2 = "/home/jg2070/minimap2/minimap2"

ap = argparse.ArgumentParser()
ap.add_argument("--old", required=True); ap.add_argument("--new", required=True)
ap.add_argument("--in", dest="inp", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--flank", type=int, default=250); ap.add_argument("--minq", type=int, default=30)
ap.add_argument("--mincov", type=float, default=0.8); ap.add_argument("--threads", type=int, default=8)
ap.add_argument("--chrom-map")
a = ap.parse_args()

d = pd.read_csv(a.inp, sep="\t", dtype={"chrom": str})
if not os.path.exists(a.old + ".fai"):
    subprocess.run([f"{BIN}/samtools", "faidx", a.old], check=True)
sizes = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.old + ".fai")}
d["rid_"] = range(len(d))
tmp = tempfile.mkdtemp(prefix="recomb_lift_", dir=os.path.dirname(os.path.abspath(a.out)))
reg = os.path.join(tmp, "regions.txt")
keep = []
with open(reg, "w") as f:
    for r in d.itertuples():
        L = sizes.get(r.chrom)
        if L is None:
            continue
        s, e = max(1, r.pos - a.flank), min(L, r.pos + a.flank)
        f.write(f"{r.chrom}:{s}-{e}\n"); keep.append((r.rid_, r.chrom, s, e, r.pos))
fa = os.path.join(tmp, "flanks.fa")
subprocess.run(f"{BIN}/samtools faidx {a.old} -r {reg} > {fa}", shell=True, check=True)
# rename to ids, in order
names = [f"p{i}" for i, *_ in keep]
seqs, cur = [], None
for l in open(fa):
    if l.startswith(">"):
        cur = []; seqs.append(cur)
    else:
        cur.append(l.strip())
with open(fa, "w") as f:
    for n, s in zip(names, seqs):
        f.write(f">{n}\n{''.join(s)}\n")
paf = os.path.join(tmp, "hits.paf")
subprocess.run(f"{MM2} -x sr -c --cs --secondary=no -I 64G -t {a.threads} {a.new} {fa} > {paf} 2> {tmp}/mm2.log",
               shell=True, check=True)
info = {f"p{i}": (c, s, e, p) for i, c, s, e, p in keep}
cmap = dict(l.rstrip("\n").split("\t")[:2] for l in open(a.chrom_map)) if a.chrom_map else None
rows, n_low, n_chr, seen = {}, 0, 0, set()
for l in open(paf):
    f = l.rstrip("\n").split("\t")
    q, qlen, qs, qe, strand, t, ts, te, mapq = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[11])
    if q in seen:            # only the first (primary) alignment of each position counts, pass or fail
        continue
    seen.add(q)
    if mapq < a.minq or (qe - qs) < a.mincov * qlen:
        n_low += 1; continue
    oc, os_, oe, op = info[q]
    if cmap is not None and cmap.get(oc) != t:
        n_chr += 1; continue
    off = op - os_                      # 0-based offset of the position within the flank sequence
    cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
    # walk the alignment: query coordinate in the alignment's orientation
    qo = off if strand == "+" else qlen - 1 - off
    qi = qs if strand == "+" else qlen - qe   # cs runs along the target; on "-" the query is reverse-complemented
    ti, hit = ts, None
    for op_, val in re.findall(r"([:*+\-~])([A-Za-z0-9]+)", cs):
        if op_ == ":":
            n = int(val)
            if qi <= qo < qi + n:
                hit = ti + (qo - qi); break
            qi += n; ti += n
        elif op_ == "*":
            if qi == qo:
                hit = ti; break
            qi += 1; ti += 1
        elif op_ == "+":                 # insertion in query
            if qi <= qo < qi + len(val):
                hit = ti; break
            qi += len(val)
        elif op_ == "-":
            ti += len(val)
    if hit is None:
        n_low += 1; continue
    rows[q] = (t, hit + 1, mapq, strand)
d2 = d.copy()
lift = pd.DataFrame([(int(k[1:]),) + v for k, v in rows.items()], columns=["rid_", "new_chrom", "new_pos", "mapq", "strand"])
out = d2.merge(lift, on="rid_").drop(columns="rid_")
out.to_csv(a.out, sep="\t", index=False)
print(f"[recomb_lift] {len(d)} positions; {len(keep)} with flanks; placed {len(out)} "
      f"({len(out) / max(len(d), 1):.1%}); low MAPQ/cover {n_low}; other chromosome {n_chr}; "
      f"unaligned {len(keep) - len(seen)}; failed position walk {len(seen) - len(rows) - n_low - n_chr}",
      file=sys.stderr)
subprocess.run(["rm", "-rf", tmp])
