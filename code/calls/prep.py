#!/usr/bin/env python3
"""Convert a species' track inputs into the 4 inputs of Piotr Wlodzimierz's
pericentromere mapper (55_map_centromeric_regions_{cli,v2}.R; see code/calls/README.md):

  <out>/<sp>.fa.fai   chromosomes used by the tracks (windows.bed), from genome.fa.fai
  <out>/genes.gff3    gene spans from genes.bed, written as CDS rows
  <out>/repeats.csv   tandem arrays (--tan: TRASH, data/trash_arrays/; FasTAN, data/tandem_arrays/,
                      for the genomes not yet run with TRASH) in TRASH column layout
                      (seqID,start,end,width,strand,class)
  <out>/te.gff3       --te gff:PATH  classified TE annotation (EDTA-style types)
                      --te softmask  soft-masked runs minus tandem arrays, typed
                                     "LTR_proxy_softmask" so the mapper's LTR regex
                                     counts them
                      --te none      no TE source (one dummy non-LTR row, so the
                                     mapper's GFF3 check passes and LTR coverage = 0)

ponytail: gene SPANS stand in for CDS (introns included). The mapper scores windows
by genome-wide percentile ranks, so only the spatial pattern matters, and genes.bed
is the annotation already validated against each assembly by the tracks.
ponytail: softmask is a pan-repeat proxy for LTRs (LTR-RTs dominate plant repeat
content); check it against EDTA where both exist (maize) before trusting it.

Usage (settings per genome in code/calls/species.tsv):
  code/calls/prep.py SP --te softmask --censat CEN178:170-186 --tan data/trash_arrays/SP.bed.gz [--minlen 1000]
  code/calls/prep.py SP --te gff:scratch/SP/te_edta.gff3.gz --te-chroms-only ...
"""
import argparse, gzip, os, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sp")
    ap.add_argument("--dir", help="species scratch dir (default scratch/<sp>)")
    ap.add_argument("--out", help="default results/pericen/<sp>/input")
    ap.add_argument("--te", required=True, help="gff:PATH | softmask | none")
    ap.add_argument("--genes", help="gene bed (default <dir>/genes.bed)")
    ap.add_argument("--tan", help="tandem arrays bed, plain or gzipped: chromosome, start, end, period (TRASH: "
                                  "data/trash_arrays/<sp>.bed.gz; default data/tandem_arrays/<sp>.bed.gz, FasTAN, "
                                  "else <dir>/tan_arrays.bed)")
    ap.add_argument("--censat", nargs="*", default=[],
                    help="NAME:LO-HI monomer-period band(s) of the centromeric satellite")
    ap.add_argument("--minlen", type=int, default=1000,
                    help="drop non-centromeric tandem arrays shorter than this (bp)")
    ap.add_argument("--censat-minlen", type=int, default=10000,
                    help="centromeric-satellite arrays shorter than this become generic TR "
                         "(Piotr: pick a minimum in the 1-25 kb range from the length histogram)")
    ap.add_argument("--split-censat", type=int, default=0,
                    help="write centromeric-satellite arrays as consecutive pieces of this many bp "
                         "(0 = off). TRASH emits one row per monomer, FasTAN one per array; the mapper "
                         "drops satellite clusters with <2 rows strictly inside them, which deletes "
                         "clusters of 2-3 whole FasTAN arrays. Pieces restore TRASH-like row counts.")
    ap.add_argument("--ltr-attr", help="retype TE gff rows: column 3 becomes LTR_retrotransposon "
                    "if column 9 matches this regex, else non_LTR_repeat (e.g. 'Class=RL' for "
                    "Wicker codes; '.' = count every TE as LTR, the softmask-like sensitivity test)")
    ap.add_argument("--te-chroms-only", action="store_true",
                    help="analyse only the chromosomes that carry rows in the --te gff (Rosa canina: the EDTA "
                         "intact annotation of S27 covers 28 of its 35 chromosomes)")
    a = ap.parse_args()

    d = Path(a.dir) if a.dir else ROOT / "scratch" / a.sp
    out = Path(a.out) if a.out else ROOT / "results" / "pericen" / a.sp / "input"
    out.mkdir(parents=True, exist_ok=True)

    # chromosomes = those the tracks analysed
    chroms = []
    for line in open(d / "windows.bed"):
        c = line.split("\t", 1)[0]
        if not chroms or chroms[-1] != c:
            if c not in chroms:
                chroms.append(c)
    if a.te_chroms_only:
        if not a.te.startswith("gff:"):
            sys.exit("--te-chroms-only needs --te gff:PATH")
        te_chroms = {line.split("\t", 1)[0] for line in opener(a.te[4:]) if not line.startswith("#")}
        dropped = [c for c in chroms if c not in te_chroms]
        chroms = [c for c in chroms if c in te_chroms]
        print(f"[{a.sp}] --te-chroms-only: {len(chroms)} chromosomes kept, {len(dropped)} without TE rows dropped: "
              + " ".join(dropped))
    cset = set(chroms)
    sizes_src = d / "genome.fa.fai" if (d / "genome.fa.fai").exists() else d / "chrom.sizes"
    sizes = {}
    with open(out / f"{a.sp}.fa.fai", "w") as fo:
        for line in open(sizes_src):
            f = line.rstrip("\n").split("\t")
            if f[0] in cset:
                sizes[f[0]] = int(f[1])
                fo.write("\t".join(f[:2] + (f[2:5] if len(f) >= 5 else ["0", "60", "61"])) + "\n")
    missing = cset - sizes.keys()
    if missing:
        sys.exit(f"[{a.sp}] chromosomes in windows.bed missing from {sizes_src}: {sorted(missing)[:5]}")

    # genes -> CDS rows
    n = 0
    with open(out / "genes.gff3", "w") as fo:
        fo.write("##gff-version 3\n")
        for line in opener(a.genes or d / "genes.bed"):
            c, s, e = line.split("\t")[:3]
            if c in cset:
                n += 1
                fo.write(f"{c}\ttracks\tCDS\t{int(s)+1}\t{int(e)}\t.\t+\t0\tID=g{n}\n")
    print(f"[{a.sp}] genes: {n} spans")

    # tandem arrays -> TRASH-layout csv
    bands = []
    for spec in a.censat:
        name, rng = spec.split(":")
        lo, hi = map(float, rng.split("-"))
        bands.append((name, lo, hi))
    packaged = ROOT / "data" / "tandem_arrays" / f"{a.sp}.bed.gz"   # arrays >= 1 kb, all that is used below
    tan = Path(a.tan) if a.tan else (packaged if packaged.exists() else d / "tan_arrays.bed")
    counts = {}
    with open(out / "repeats.csv", "w") as fo:
        fo.write("seqID,start,end,width,strand,class\n")
        for line in opener(tan):
            f = line.rstrip("\n").split("\t")
            c, s, e, per = f[0], int(f[1]), int(f[2]), float(f[3])
            if c not in cset:
                continue
            cls = next((nm for nm, lo, hi in bands if lo <= per <= hi), "TR")
            if cls != "TR" and e - s < a.censat_minlen:
                cls = "TR"
            if cls == "TR" and e - s < a.minlen:
                continue
            step = a.split_censat if (cls != "TR" and a.split_censat > 0) else e - s
            for ps in range(s, e, step):
                pe = min(ps + step, e)
                counts[cls] = counts.get(cls, 0) + 1
                fo.write(f"{c},{ps+1},{pe},{pe-ps},+,{cls}\n")
    print(f"[{a.sp}] repeats: {counts}")
    for nm, *_ in bands:
        if not counts.get(nm):
            sys.exit(f"[{a.sp}] censat class {nm} matched no arrays - check the period band")

    # TE annotation
    te_out = out / "te.gff3"
    if a.te.startswith("gff:"):
        n = bad = nltr = 0
        rx = re.compile(a.ltr_attr) if a.ltr_attr else None
        with open(te_out, "w") as fo:
            fo.write("##gff-version 3\n")
            for line in opener(a.te[4:]):
                if line.startswith("#"):
                    continue
                f = line.split("\t")
                if len(f) == 9 and f[0] in cset:
                    n += 1
                    bad += int(f[4]) > sizes[f[0]]
                    if rx:
                        f[2] = "LTR_retrotransposon" if rx.search(f[8]) else "non_LTR_repeat"
                    nltr += bool(re.search(r"(?i)^(?!.*non[-_]?LTR).*LTR", f[2]))
                    fo.write("\t".join(f))
        print(f"[{a.sp}] TE gff rows on chromosomes: {n}, LTR-typed: {nltr} (beyond chrom end: {bad})")
        if n == 0 or bad > 0.001 * n:
            sys.exit(f"[{a.sp}] TE gff does not match this assembly")
    elif a.te == "softmask":
        runs = out / "softmask_runs.bed"
        pat = re.compile(rb"[acgtn]+")
        with open(runs, "w") as fo:
            name, buf = None, []

            def flush():
                if name in cset:
                    seq = b"".join(buf)
                    for m in pat.finditer(seq):
                        if m.end() - m.start() >= 50:
                            fo.write(f"{name}\t{m.start()}\t{m.end()}\n")

            with open(d / "genome.fa", "rb") as fa:
                for line in fa:
                    if line[:1] == b">":
                        flush()
                        name, buf = line[1:].split()[0].decode(), []
                    elif name in cset:
                        buf.append(line.rstrip())
                flush()
        # subtract every tandem array (any length): those are scored as repeats, not LTRs
        tanbed = out / "tan_all.bed"
        subprocess.run(f"gzip -cdf {tan} | awk 'BEGIN{{OFS=\"\\t\"}}{{print $1,$2,$3}}' | sort -k1,1 -k2,2n > {tanbed}",
                       shell=True, check=True)
        res = subprocess.run(f"sort -k1,1 -k2,2n {runs} | bedtools subtract -a - -b {tanbed}",
                             shell=True, check=True, capture_output=True, text=True).stdout
        n = bp = 0
        with open(te_out, "w") as fo:
            fo.write("##gff-version 3\n")
            for line in res.splitlines():
                c, s, e = line.split("\t")
                n += 1
                bp += int(e) - int(s)
                fo.write(f"{c}\tsoftmask\tLTR_proxy_softmask\t{int(s)+1}\t{e}\t.\t+\t.\tID=sm{n}\n")
        runs.unlink(); tanbed.unlink()
        print(f"[{a.sp}] softmask LTR proxy: {n} runs, {bp/sum(sizes.values()):.1%} of chromosomes")
    elif a.te == "none":
        c = chroms[0]
        with open(te_out, "w") as fo:   # ponytail: dummy row keeps the mapper's GFF3 check happy
            fo.write(f"##gff-version 3\n{c}\tnone\tno_TE_annotation\t1\t2\t.\t+\t.\tID=none\n")
        print(f"[{a.sp}] no TE source: LTR term will be 0")
    else:
        sys.exit("--te must be gff:PATH, softmask or none")


if __name__ == "__main__":
    main()
