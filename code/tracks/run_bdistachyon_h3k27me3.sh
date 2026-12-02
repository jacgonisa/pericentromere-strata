#!/usr/bin/env bash
# Add published Brachypodium distachyon H3K27me3 ChIP-seq from PMID 30063801.
# Dataset: PRJNA360125 / SRP096034, runs SRR5145022-24.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DATASETS=datasets
ACC=GCA_036872535.1
SP=bdistachyon
W=100000
THREADS="${THREADS:-8}"
DIR="$ROOT/scratch/$SP"


mkdir -p "$DIR" "$ROOT/logs"
cd "$DIR"

if [ ! -s genome.fa ]; then
  for i in $(seq 1 120); do
    [ -s genome.fa ] && samtools faidx genome.fa >/dev/null 2>&1 && break
    sleep 15
  done
fi

if [ ! -s genome.fa ] || ! samtools faidx genome.fa >/dev/null 2>&1; then
  tmpzip="$ACC.h3k27.zip"
  tmpdir="ncbi_dataset_h3k27"
  rm -rf "$tmpdir" "$tmpzip"
  "$DATASETS" download genome accession "$ACC" --include genome --filename "$tmpzip"
  unzip -o -q "$tmpzip" -d "$tmpdir"
  fna=$(find "$tmpdir" -name '*_genomic.fna' | head -1)
  awk '/^>/{ if(match($0,/chromosome [1-5]([, ]|$)/)){h=$0; sub(/^.*chromosome /,">",h); sub(/[, ].*$/, "", h); keep=1}else keep=0; if(keep)print h; next} keep' "$fna" > genome.fa
fi

samtools faidx genome.fa
cut -f1,2 genome.fa.fai > chrom.sizes
bedtools makewindows -g chrom.sizes -w "$W" | sort -k1,1 -k2,2n > windows.bed

cd "$ROOT"
THREADS="$THREADS" bash code/tracks/epi_track.sh "$SP" H3K27me3 chip SRR5145022,SRR5145023,SRR5145024

# The restored scratch dir may not include genecov/TE/satellite/GC beds, so fold
# only H3K27me3 and append it to the existing canonical Brachypodium table.
python code/tracks/metaprofile.py \
  --dir "$DIR" \
  --sizes "$DIR/chrom.sizes" \
  --cen "data/centromeres/$SP.tsv" \
  --species "$SP" \
  --nbins 100 \
  --tracks H3K27me3:H3K27me3.bed \
  --out "$DIR/H3K27me3.profile.tsv"
awk 'BEGIN{FS=OFS="\t"} NR==1 || $4!="H3K27me3"' "data/profiles/$SP.tsv" > "$DIR/$SP.no_h3k27me3.tsv"
tail -n +2 "$DIR/H3K27me3.profile.tsv" >> "$DIR/$SP.no_h3k27me3.tsv"
mv "$DIR/$SP.no_h3k27me3.tsv" "data/profiles/$SP.tsv"

