#!/usr/bin/env python3
"""Stage 0b of the jujube crossover re-calling: parental marker classes from scratch/recomb/zjujuba/parents.bcf
(bcftools call -m on female FJMS = SRR21452033 and male MJ5 = SRR21452034; see recomb_prep_zjujuba_0_parents.sh).

Filters (both parents): biallelic SNP, QUAL >= 30, INFO/MQ >= 40, each parent's DP within [0.5, 2] x its genome
median (parents/depth_median.tsv). Het parent: GT 0/1 with >= 3 reads of each allele and allele fraction 0.2-0.8.
Hom parent: GT 0/0 or 1/1, >= 8 reads, zero reads of the other allele. Classes:
  F  : female het, male hom  (column 'x' = the male's allele, carried by every F1; 'y' = the female-specific allele)
  M  : male het, female hom  (x = female allele, y = male-specific allele)
  AB : both hom, different (x = female allele, y = male allele; every true F1 is x/y)
No filter on nearby variants: a <10-bp cluster filter was tried first and removed 40% of the markers, most of them in
divergent (variant-dense) regions, i.e. preferentially in the pericentromeres; paralog artefacts are removed in
stage 2 instead (markers not linked to their neighbours, or discordant with the inferred haplotypes).
Writes scratch/recomb/zjujuba/markers.tsv.gz (chrom, pos, ref, alt, cls, x, y), sites.pos.gz (chrom, pos of every
biallelic SNP with QUAL >= 20 in the parents: the superset the F1 are counted at in stage 1, so the marker filters
can be changed without re-running stage 1) and markers_summary.tsv.
"""
import gzip, subprocess, sys
from pathlib import Path

W = Path("/mnt/ssd-4tb/REVIEW/scratch/recomb/zjujuba")
BCF = "/home/jg2070/miniforge3/envs/pggb074/bin/bcftools"
med = dict(l.split() for l in open(W / "parents/depth_median.tsv"))
mf, mm = float(med["fem"]), float(med["mal"])
lo_f, hi_f, lo_m, hi_m = 0.5 * mf, 2 * mf, 0.5 * mm, 2 * mm
print(f"depth medians female {mf} male {mm}; DP windows F {lo_f}-{hi_f} M {lo_m}-{hi_m}")

cmd = [BCF, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/MQ[\t%GT\t%AD]\n", str(W / "parents.bcf")]
p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)

def parse(gt, ad):
    gt = gt.replace("|", "/")
    try:
        a = [int(v) for v in ad.split(",")]
    except ValueError:
        return None, None
    return gt, a

n = {"variants": 0, "sites_biallelic_snp_q20": 0, "biallelic_snp_q30_mq40": 0, "depth_ok": 0, "F": 0, "M": 0, "AB": 0}
rows = []           # (chrom, pos, ref, alt, cls, gt_female, gt_male)
sites = gzip.open(W / "sites.pos.gz.tmp", "wt")
for line in p.stdout:
    c, pos, ref, alt, q, mq, gf, adf, gm, adm = line.rstrip("\n").split("\t")
    n["variants"] += 1
    pos = int(pos)
    if len(ref) == 1 and len(alt) == 1 and alt != "." and float(q) >= 20:
        sites.write(f"{c}\t{pos}\n"); n["sites_biallelic_snp_q20"] += 1
    if len(ref) != 1 or len(alt) != 1 or alt == "." or float(q) < 30 or mq == "." or float(mq) < 40:
        continue
    n["biallelic_snp_q30_mq40"] += 1
    gf, af = parse(gf, adf); gm, am = parse(gm, adm)
    if af is None or am is None or len(af) != 2 or len(am) != 2:
        continue
    df, dm = sum(af), sum(am)
    if not (lo_f <= df <= hi_f and lo_m <= dm <= hi_m):
        continue
    n["depth_ok"] += 1
    def het(g, a):
        return g == "0/1" and min(a) >= 3 and 0.2 <= a[1] / sum(a) <= 0.8
    def hom(g, a):   # >= 8 reads, so a het is missed with p <= 0.5^8 = 0.4%
        return sum(a) >= 8 and ((g == "0/0" and a[1] == 0) or (g == "1/1" and a[0] == 0))
    if het(gf, af) and hom(gm, am):
        rows.append((c, pos, ref, alt, "F", gf, gm))
    elif hom(gf, af) and het(gm, am):
        rows.append((c, pos, ref, alt, "M", gf, gm))
    elif hom(gf, af) and hom(gm, am) and gf != gm:
        rows.append((c, pos, ref, alt, "AB", gf, gm))
p.wait()
sites.close()

out = gzip.open(W / "markers.tsv.gz.tmp", "wt")
out.write("chrom\tpos\tref\talt\tcls\tx\ty\n")
for c, pos, ref, alt, cls, gf, gm in rows:
    if cls == "F":     # male hom: x = male allele
        x = ref if gm == "0/0" else alt
    else:              # M and AB: x = female (hom) allele
        x = ref if gf == "0/0" else alt
    y = alt if x == ref else ref
    out.write(f"{c}\t{pos}\t{ref}\t{alt}\t{cls}\t{x}\t{y}\n")
    n[cls] += 1
out.close()
(W / "markers.tsv.gz.tmp").rename(W / "markers.tsv.gz")
(W / "sites.pos.gz.tmp").rename(W / "sites.pos.gz")
with open(W / "markers_summary.tsv", "w") as f:
    for k, v in n.items():
        f.write(f"{k}\t{v}\n")
        print(k, v)
