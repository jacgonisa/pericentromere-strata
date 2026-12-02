#!/usr/bin/env bash
# Process Brachypodium distachyon Bd21 WGBS for pericentromere delimitation.
# Uses the already downloaded SRR1972495 EpiGnome PBAT paired FASTQs.
# Restores the T2T genome only; no windowmasker, no repeat/gene rebuild.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DATASETS=datasets
PY=python3
SP=bdistachyon
ACC=GCA_036872535.1
W=100000
THREADS="${THREADS:-16}"
DIR="$ROOT/scratch/$SP"
READ1="$DIR/epi_reads/SRR1972495_1.fastq.gz"
READ2="$DIR/epi_reads/SRR1972495_2.fastq.gz"

mkdir -p "$DIR" "$DIR/wgbs" "$ROOT/logs"
cd "$DIR"

if [ ! -s genome.fa ]; then
  "$DATASETS" download genome accession "$ACC" --include genome --filename "$ACC.zip"
  rm -rf ncbi_dataset README.md md5sum.txt
  unzip -o -q "$ACC.zip"
  fna=$(find ncbi_dataset/data -name '*_genomic.fna' | head -1)
  awk '/^>/{ if(match($0,/chromosome [1-5]([, ]|$)/)){h=$0; sub(/^.*chromosome /,">",h); sub(/[, ].*$/, "", h); keep=1}else keep=0; if(keep)print h; next} keep' "$fna" > genome.fa
fi
samtools faidx genome.fa
cut -f1,2 genome.fa.fai > chrom.sizes
bedtools makewindows -g chrom.sizes -w "$W" | sort -k1,1 -k2,2n > windows.bed

# Bismark genome preparation on a genome-only folder.
mkdir -p bismark_genome
cp -f genome.fa bismark_genome/genome.fa
if [ ! -d bismark_genome/Bisulfite_Genome ]; then
  bismark_genome_preparation --bowtie2 --parallel "$THREADS" bismark_genome
fi

# EpiGnome PBAT library from Bd21 reference line.
if [ ! -s wgbs/SRR1972495_bismark.bam ]; then
  bismark --genome bismark_genome --bowtie2 --pbat -p "$THREADS"     -1 "$READ1" -2 "$READ2"     --basename SRR1972495_bismark     -o wgbs
fi
BAM=$(find wgbs -maxdepth 1 -name 'SRR1972495_bismark*.bam' | head -1)
[ -s "$BAM" ] || { echo "no Bismark BAM found"; exit 1; }

if [ ! -s wgbs/SRR1972495_bismark.sorted.bam ]; then
  samtools sort -@ "$THREADS" -o wgbs/SRR1972495_bismark.sorted.bam "$BAM"
  samtools index wgbs/SRR1972495_bismark.sorted.bam
fi

# Extract fractional CG and CHG methylation; CHG is the main plant pericentromere proxy.
if [ ! -s wgbs/SRR1972495_CpG.meth.bedGraph ] || [ ! -s wgbs/SRR1972495_CHG.meth.bedGraph ]; then
  MethylDackel extract --mergeContext --CHG --fraction -@ "$THREADS"     -o wgbs/SRR1972495 genome.fa wgbs/SRR1972495_bismark.sorted.bam
fi

# Window-average methylation fractions. Missing windows become 0 for plotting.
for spec in CpG:mCG CHG:mCHG; do
  ctx=${spec%%:*}; mark=${spec##*:}
  bg="wgbs/SRR1972495_${ctx}.meth.bedGraph"
  out="$DIR/${mark}.bed"
  bedtools map -a windows.bed -b "$bg" -c 4 -o mean 2>/dev/null     | awk 'BEGIN{OFS="	"}{v=$4; if(v==".") v=0; print $1,$2,$3,v}'     | sort -k1,1 -k2,2n > "$out"
done

# Fold methylation only, then append to existing genomic Brachypodium profile.
"$PY" "$ROOT/code/tracks/metaprofile.py"   --dir "$DIR"   --sizes "$DIR/chrom.sizes"   --cen "$ROOT/data/centromeres/$SP.tsv"   --species "$SP"   --nbins 100   --tracks mCG:mCG.bed,mCHG:mCHG.bed   --out "$DIR/methylation.profile.tsv"

awk 'BEGIN{FS=OFS="	"} NR==1 || ($4!="mCG" && $4!="mCHG")' "$ROOT/data/profiles/$SP.tsv" > "$DIR/$SP.no_methyl.tsv"
tail -n +2 "$DIR/methylation.profile.tsv" >> "$DIR/$SP.no_methyl.tsv"
mv "$DIR/$SP.no_methyl.tsv" "$ROOT/data/profiles/$SP.tsv"

