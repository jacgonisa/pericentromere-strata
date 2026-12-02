#!/usr/bin/env bash
# Build Rosa canina S27 methylation tracks from PRJNA1111045 / SRR32424403.
# Source: NextSeq 2000 paired-end Enzymatic Methyl-seq of Rosa canina.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

PY=python3
SP=rcanina
RUN=SRR32424403
THREADS="${THREADS:-12}"
DIR="$ROOT/scratch/$SP"
RAW="$ROOT/raw/rosa_canina/methylation"
LOG="$ROOT/logs/rosa_canina_methylation.log"
mkdir -p "$RAW" "$DIR/wgbs" "$ROOT/logs"
cd "$DIR"

[ -s genome.fa ] || { echo "[rcanina methylation] need $DIR/genome.fa; run code/tracks/build_rosa_canina_simple.sh first"; exit 1; }
[ -s windows.bed ] || { echo "[rcanina methylation] need $DIR/windows.bed; run code/tracks/build_rosa_canina_simple.sh first"; exit 1; }
[ -s "$ROOT/data/centromeres/$SP.tsv" ] || { echo "[rcanina methylation] need data/centromeres/$SP.tsv"; exit 1; }

URL1="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR324/003/SRR32424403/SRR32424403_1.fastq.gz"
URL2="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR324/003/SRR32424403/SRR32424403_2.fastq.gz"
FQ1="$RAW/${RUN}_1.fastq.gz"
FQ2="$RAW/${RUN}_2.fastq.gz"

fetch() {
  local url="$1" out="$2"
  if [ ! -s "$out" ]; then
    echo "[rcanina methylation] downloading $(basename "$out")"
    curl -L -C - --retry 5 --retry-delay 10 "$url" -o "$out"
  fi
}
fetch "$URL1" "$FQ1"
fetch "$URL2" "$FQ2"

# Bismark genome preparation on a genome-only folder. This is large but cached.
mkdir -p bismark_genome
if [ ! -s bismark_genome/genome.fa ]; then
  ln -sf ../genome.fa bismark_genome/genome.fa
fi
if [ ! -d bismark_genome/Bisulfite_Genome ]; then
  echo "[rcanina methylation] preparing Bismark genome index"
  bismark_genome_preparation --bowtie2 --parallel "$THREADS" bismark_genome
fi

# Enzymatic Methyl-seq is processed with the same bisulfite-aware alignment/extraction path.
if [ ! -s "wgbs/${RUN}_bismark_pe.bam" ] && [ ! -s "wgbs/${RUN}_bismark.sorted.bam" ]; then
  echo "[rcanina methylation] aligning $RUN"
  bismark --genome bismark_genome --bowtie2 --gzip -p "$THREADS" \
    -1 "$FQ1" -2 "$FQ2" \
    --basename "${RUN}_bismark" \
    -o wgbs
fi
BAM="$(find wgbs -maxdepth 1 \( -name "${RUN}_bismark*.bam" ! -name "*.sorted.bam" \) | head -1)"
if [ ! -s "wgbs/${RUN}_bismark.sorted.bam" ]; then
  [ -s "$BAM" ] || { echo "[rcanina methylation] no Bismark BAM found"; exit 1; }
  echo "[rcanina methylation] sorting BAM"
  samtools sort -@ "$THREADS" -o "wgbs/${RUN}_bismark.sorted.bam" "$BAM"
  samtools index "wgbs/${RUN}_bismark.sorted.bam"
  rm -f "$BAM"
fi

if [ ! -s "wgbs/${RUN}_CpG.meth.bedGraph" ] || [ ! -s "wgbs/${RUN}_CHG.meth.bedGraph" ]; then
  echo "[rcanina methylation] extracting CpG and CHG methylation fractions"
  MethylDackel extract --mergeContext --CHG --fraction -@ "$THREADS" \
    -o "wgbs/${RUN}" genome.fa "wgbs/${RUN}_bismark.sorted.bam"
fi

for spec in CpG:mCG CHG:mCHG; do
  ctx="${spec%%:*}"
  mark="${spec##*:}"
  bg="wgbs/${RUN}_${ctx}.meth.bedGraph"
  out="$DIR/${mark}.bed"
  [ -s "$bg" ] || { echo "[rcanina methylation] missing $bg"; exit 1; }
  bedtools map -a windows.bed -b "$bg" -c 4 -o mean 2>/dev/null \
    | awk 'BEGIN{OFS="\t"}{v=$4; if(v==".") v=0; print $1,$2,$3,v}' \
    | sort -k1,1 -k2,2n > "$out"
done

"$PY" "$ROOT/code/tracks/metaprofile.py" \
  --dir "$DIR" \
  --sizes "$DIR/chromosomes.sizes" \
  --cen "$ROOT/data/centromeres/$SP.tsv" \
  --species "$SP" \
  --nbins 100 \
  --tracks mCG:mCG.bed,mCHG:mCHG.bed \
  --out "$DIR/methylation.profile.tsv"

awk 'BEGIN{FS=OFS="\t"} NR==1 || ($4!="mCG" && $4!="mCHG")' "$ROOT/data/profiles/$SP.tsv" > "$DIR/$SP.no_methyl.tsv"
tail -n +2 "$DIR/methylation.profile.tsv" >> "$DIR/$SP.no_methyl.tsv"
mv "$DIR/$SP.no_methyl.tsv" "$ROOT/data/profiles/$SP.tsv"

"$PY" "$ROOT/code/tracks/metaprofile_perchrom.py" \
  --dir "$DIR" \
  --sizes "$DIR/chromosomes.sizes" \
  --cen "$ROOT/data/centromeres/$SP.tsv" \
  --species "$SP" \
  --nbins 100 \
  --tracks gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed,mCG:mCG.bed,mCHG:mCHG.bed \
  --out "$ROOT/data/profiles/${SP}_perchrom.tsv"


echo "[rcanina methylation] done: $DIR/mCG.bed $DIR/mCHG.bed and data/profiles/$SP.tsv updated"
