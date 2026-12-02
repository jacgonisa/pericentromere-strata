#!/usr/bin/env bash
# Brachypodium distachyon: rebuild every column of data/profiles/bdistachyon.tsv on one assembly, the Bd21
# T2T assembly GCA_036872535.1 used for the epigenome columns and the pericentromere calls, and take
# the centromere from the CentBd satellite (FasTAN arrays with period 150-165 bp), as for the other
# satellite genomes. This replaces the earlier genomic columns (from upgrade_t2t.sh, on Bd21 v3.0
# coordinates) and the heterochromatin-peak centromere file, which put the chr3 centromere at
# 10 Mb instead of the CentBd array at 25 Mb.
#
# Inputs in scratch/bdistachyon/, all on GCA_036872535.1:
#   genome.fa, chrom.sizes, windows.bed   NCBI soft-masked FASTA and 100-kb windows (run_bdistachyon_h3k27me3.sh)
#   genes.bed        miniprot of Ensembl Plants Bd v3.0 proteins (the pericentromere-stage gene set)
#   tan_arrays.bed   FasTAN arrays (chrom, start, end, period, score)
#   H3K27me3.bed, mCG.bed, mCHG.bed       per-window epigenome values (run_bdistachyon_h3k27me3.sh,
#                                          run_bdistachyon_wgbs.sh)
# Outputs: data/centromeres/bdistachyon.tsv, data/profiles/bdistachyon.tsv
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
D="$ROOT/scratch/bdistachyon"; T="$ROOT/code/tracks"
cd "$D"
bedtools nuc -fi genome.fa -bed windows.bed 2>/dev/null | tail -n +2 \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$5}' | sort -k1,1 -k2,2n > gc.bed
bedtools coverage -a windows.bed -b <(sort -k1,1 -k2,2n genes.bed) 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > genecov.bed
python3 "$T/softmask_windows.py" genome.fa windows.bed | sort -k1,1 -k2,2n > tecov.bed
awk '$4>=150 && $4<=165' tan_arrays.bed | sort -k1,1 -k2,2n | cut -f1,2,3 | bedtools merge -i - > censat.bed
bedtools coverage -a windows.bed -b censat.bed 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > satcov.bed
python3 "$T/call_cen.py" --signal satcov.bed --frac 0.25 > "$ROOT/data/centromeres/bdistachyon.tsv"
python3 "$T/metaprofile.py" --dir "$D" --sizes chrom.sizes --cen "$ROOT/data/centromeres/bdistachyon.tsv" \
  --species bdistachyon --nbins 100 \
  --tracks "gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed,H3K27me3:H3K27me3.bed,mCG:mCG.bed,mCHG:mCHG.bed" \
  --out "$ROOT/data/profiles/bdistachyon.tsv"
cat "$ROOT/data/centromeres/bdistachyon.tsv"
