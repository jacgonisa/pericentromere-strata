#!/usr/bin/env bash
# Per-chromosome TEL->CEN potato tracks showing centromere heterogeneity
# (outputs: scratch/stuberosum_t2t/{chrom.sizes,windows.bed,gc,genecov,tecov,satcov}.bed, tan_arrays.bed,
# data/centromeres/stuberosum_pc.tsv, data/profiles/stuberosum_perchrom.tsv):
# some chromosomes satellite-based, others transposon-based (Genome Biology 2026
# HuaShu4; Plant Comm 2024 S. commersonii). Built on the De_hap2 T2T assembly.
#
# Per user direction: satellite line = FasTAN tandem coverage, NO period filter
# (only drop tiny scattered microsatellites: keep arrays >10 kb). No windowmasker.
# TE/repeat line = existing softmask lowercase fraction from the De_hap2 FASTA.
# CENH3 for potato is NGDC-only, so the centromere is the interior gene-density
# minimum (independent of the satellite) -- imprecise but it still separates the
# chromosomes, and the TE-based set (chr 1,3,5,6,8,10,12) contains all five of the
# paper's TE-based chromosomes (5,6,8,10,12).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=python3
FASTAN=FasTAN; TANBED=tanbed
SP=stuberosum_t2t; DIR="$ROOT/scratch/$SP"; ACC=GCA_049996055.1; cd "$DIR"

# genome (12 chromosomes) -- assumes t2t/$ACC.zip already downloaded
[ -s genome.fa ] || { unzip -o -q t2t/*.zip -d t2t/ex
  fna=$(find t2t/ex -name '*_genomic.fna' | head -1)
  awk '/^>/{ if(match($0,/chromosome ([A-Za-z0-9]+),/,m)){h=">"m[1];keep=1}else keep=0; if(keep)print h; next} keep' "$fna" > genome.fa; }
samtools faidx genome.fa; cut -f1,2 genome.fa.fai > chrom.sizes
bedtools makewindows -g chrom.sizes -w 100000 | sort -k1,1 -k2,2n > windows.bed

# genes: liftoff from DM (SolTub_3.0) -- see logs/potato_liftoff.log; expects genes.bed
[ -s genes.bed ] || { echo "need genes.bed (liftoff DM -> De_hap2)"; exit 1; }

# tracks
bedtools nuc -fi genome.fa -bed windows.bed 2>/dev/null | tail -n +2 \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$5}' | sort -k1,1 -k2,2n > gc.bed
bedtools coverage -a windows.bed -b genes.bed 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > genecov.bed
# Existing softmask from De_hap2 FASTA; this is not windowmasker.
"$PY" "$ROOT/code/tracks/softmask_windows.py" genome.fa windows.bed \
  | sort -k1,1 -k2,2n > tecov.bed
# FasTAN satellite = tandem arrays >10 kb (no period filter)
[ -s tan_arrays.bed ] || { "$FASTAN" -T16 genome.fa tan 2>fastan.log
  "$TANBED" tan.1aln 2>/dev/null | awk -F'\t' 'BEGIN{OFS="\t"}{split($1,a," ");print a[1],$2,$3,$4,$5}' > tan_arrays.bed; }
awk '$3-$2>=10000' tan_arrays.bed | sort -k1,1 -k2,2n | cut -f1,2,3 | bedtools merge -i - > allsat_big.bed
bedtools coverage -a windows.bed -b allsat_big.bed 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > satcov.bed

# CEN = interior (central 80%) gene-density minimum, independent of the satellite
"$PY" - "$DIR" > "$ROOT/data/centromeres/stuberosum_pc.tsv" <<'PYEOF'
import sys,numpy as np,collections
D=sys.argv[1]; sizes={l.split()[0]:int(l.split()[1]) for l in open(f"{D}/chrom.sizes")}
gw=collections.defaultdict(list)
for l in open(f"{D}/genecov.bed"):
    c,s,e,v=l.split()[:4]; gw[c].append((int(s),int(e),float(v)))
print("chrom\tcen_start\tcen_end")
for c in sorted(gw,key=lambda x:(len(x),x)):
    a=sorted(gw[c]); L=sizes[c]
    mids=np.array([(s+e)/2 for s,e,v in a]); vals=np.array([v for s,e,v in a])
    sm=np.convolve(vals,np.ones(5)/5,mode='same')
    idx=np.where((mids>0.10*L)&(mids<0.90*L))[0]; j=idx[np.argmin(sm[idx])]
    print(f"{c}\t{int(mids[j]-300000)}\t{int(mids[j]+300000)}")
PYEOF

# per-chromosome fold + figure
"$PY" "$ROOT/code/tracks/metaprofile_perchrom.py" --dir "$DIR" --sizes chrom.sizes \
  --cen "$ROOT/data/centromeres/stuberosum_pc.tsv" --species stuberosum --nbins 100 \
  --tracks "gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed" --out "$ROOT/data/profiles/stuberosum_perchrom.tsv"
