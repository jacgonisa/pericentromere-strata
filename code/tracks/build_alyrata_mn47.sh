#!/usr/bin/env bash
# Rebuild Arabidopsis lyrata on the Novikova-lab MN47 long-read assembly
# (MN47_23122021.fasta, T2T-grade: scaffolds start with the CCCTAAA telomere
# repeat). Unlike the old Ensembl MN47 v1.0, this one RESOLVES the CEN178
# centromeric satellite (~16.6 Mb of 168-179 bp arrays vs ~130 kb collapsed).
#
# Genome supplied by hand (not in a public archive we could script): place
# MN47_23122021.fasta in raw/alyrata/. We:
#   1. liftoff genes from the old Ensembl A. lyrata assembly (same MN47 accession)
#   2. windowmasker soft-mask  -> transposon/repeat track
#   3. FasTAN CEN178 band      -> satellite track + satellite-based centromere
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=python3
FASTAN=FasTAN; TANBED=tanbed
SP=alyrata; DIR="$ROOT/scratch/$SP"; W=100000
MN47="$ROOT/raw/alyrata/MN47_23122021.fasta"   # Novikova-lab MN47 long-read assembly (manual download)
cd "$DIR"

# 0. keep the old Ensembl assembly as the liftoff reference -------------------
if [ ! -s ref_old.fa ]; then
  [ -s genome.fa ] && mv -f genome.fa ref_old.fa || { zcat -f genome.fasta.gz > ref_old.fa; }
  samtools faidx ref_old.fa
fi
zcat -f genes.gff3.gz > ref_old.gff3
# keep only features on sequences actually present in ref_old.fa (the old
# toplevel GFF also references unplaced scaffolds that keep_chroms dropped)
cut -f1 ref_old.fa.fai > ref_chroms.txt
awk -F'\t' 'FNR==NR{k[$1];next} /^#/{print;next} ($1 in k)' ref_chroms.txt ref_old.gff3 > ref_old.filt.gff3

# 1. liftoff genes  old Ensembl MN47 -> Novikova MN47 ------------------------
if [ ! -s genes_mn47.gff3 ]; then
  liftoff -p 8 -g ref_old.filt.gff3 -o genes_mn47.gff3 -dir liftoff_tmp "$MN47" ref_old.fa 2>liftoff.log || true
fi
[ -s genes_mn47.gff3 ] || { echo "liftoff produced no genes"; exit 1; }
gzip -c genes_mn47.gff3 > genes.gff3.gz
rm -f genes.bed

# 2. windowmasker soft-mask the new assembly (8 chromosome scaffolds) ---------
if [ ! -s genome.fa ]; then
  seqkit grep -r -p '^scaffold_[1-8]$' "$MN47" > mn47_chrom.fa
  windowmasker -mk_counts -in mn47_chrom.fa -out wm.counts 2>/dev/null
  windowmasker -ustat wm.counts -in mn47_chrom.fa -outfmt fasta -out genome.fa 2>/dev/null
  rm -f mn47_chrom.fa
fi
samtools faidx genome.fa

# 3. FasTAN CEN178 (cached from scratch/alyrata_mn47 if present) -------------
if [ ! -s tan_arrays.bed ]; then
  if [ -s "$ROOT/scratch/alyrata_mn47/tan_arrays.bed" ]; then
    cp "$ROOT/scratch/alyrata_mn47/tan_arrays.bed" tan_arrays.bed
  else
    "$FASTAN" -T8 genome.fa tan 2>fastan.log
    "$TANBED" tan.1aln 2>/dev/null | awk -F'\t' 'BEGIN{OFS="\t"}{split($1,a," "); print a[1],$2,$3,$4,$5}' > tan_arrays.bed
  fi
fi

# 4. tracks: CEN178 satellite-based centromere (band 165-185, ~16 Mb arrays) --
export SP DIR TE_MODE=softmask W GENE_FEAT=gene CEN_MODE=auto CENSAT_PMIN=165 CENSAT_PMAX=185
bash "$ROOT/code/tracks/compute_tracks.sh"
echo "[$SP] rebuilt on Novikova MN47 -> data/profiles/$SP.tsv"
