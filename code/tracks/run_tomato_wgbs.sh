#!/usr/bin/env bash
# Build Solanum lycopersicum WGBS methylation tracks from WT tomato SRR24733354.
# Produces mCG/mCHG window tracks and folds them into data/profiles/slycopersicum.tsv.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SP=slycopersicum
RUN="${RUN:-SRR24733354}"
THREADS="${THREADS:-12}"
DIR="$ROOT/scratch/$SP"
RAW="$ROOT/raw/$SP/methylation"
LOG="$ROOT/logs/tomato_wgbs.log"
PY=python3


mkdir -p "$RAW" "$DIR/wgbs" "$ROOT/logs"
cd "$DIR"

[ -s genome.fa ] || { echo "[tomato WGBS] need $DIR/genome.fa"; exit 1; }
[ -s windows.bed ] || { echo "[tomato WGBS] need $DIR/windows.bed"; exit 1; }
[ -s chrom.sizes ] || { echo "[tomato WGBS] need $DIR/chrom.sizes"; exit 1; }
[ -s "$ROOT/data/centromeres/$SP.tsv" ] || { echo "[tomato WGBS] need data/centromeres/$SP.tsv"; exit 1; }

ena_fastq_urls() {
  local run="$1"
  curl -sS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${run}&result=read_run&fields=fastq_ftp&format=tsv" \
    | tail -n +2 | cut -f2 | tr ';' ' '
}

fetch_fastq() {
  local url="$1"
  local out="$2"
  if [ ! -s "$out" ]; then
    echo "[tomato WGBS] downloading $(basename "$out")"
    curl -L -C - --retry 5 --retry-delay 10 "https://${url}" -o "$out"
  fi
}

urls="$(ena_fastq_urls "$RUN")"
[ -n "$urls" ] || { echo "[tomato WGBS] no ENA FASTQ URLs for $RUN"; exit 1; }
fqs=()
for url in $urls; do
  fq="$RAW/$(basename "$url")"
  fetch_fastq "$url" "$fq"
  fqs+=("$fq")
done
[ "${#fqs[@]}" -ge 2 ] || { echo "[tomato WGBS] expected paired FASTQs for $RUN"; exit 1; }

mkdir -p bismark_genome
ln -sf ../genome.fa bismark_genome/genome.fa
if [ ! -d bismark_genome/Bisulfite_Genome ]; then
  echo "[tomato WGBS] preparing Bismark genome index" | tee -a "$LOG"
  bismark_genome_preparation --bowtie2 --parallel "$THREADS" bismark_genome 2>&1 | tee -a "$LOG"
fi

sorted="wgbs/${RUN}_bismark.sorted.bam"
if [ ! -s "$sorted" ]; then
  if [ ! -s "wgbs/${RUN}_bismark_pe.bam" ]; then
    echo "[tomato WGBS] aligning $RUN" | tee -a "$LOG"
    bismark --genome bismark_genome --bowtie2 --gzip -p "$THREADS" \
      -1 "${fqs[0]}" -2 "${fqs[1]}" \
      --basename "${RUN}_bismark" \
      -o wgbs 2>&1 | tee -a "$LOG"
  fi
  echo "[tomato WGBS] sorting BAM" | tee -a "$LOG"
  samtools sort -@ "$THREADS" -o "$sorted" "wgbs/${RUN}_bismark_pe.bam"
  samtools index "$sorted"
  rm -f "wgbs/${RUN}_bismark_pe.bam"
fi

if [ ! -s "wgbs/${RUN}_CpG.meth.bedGraph" ] || [ ! -s "wgbs/${RUN}_CHG.meth.bedGraph" ]; then
  echo "[tomato WGBS] extracting CpG and CHG methylation fractions" | tee -a "$LOG"
  MethylDackel extract --mergeContext --CHG --fraction -@ "$THREADS" \
    -o "wgbs/${RUN}" genome.fa "$sorted" 2>&1 | tee -a "$LOG"
fi

sort -k1,1V -k2,2n windows.bed > windows.natsort.bed
for spec in CpG:mCG CHG:mCHG; do
  ctx="${spec%%:*}"
  mark="${spec##*:}"
  bg="wgbs/${RUN}_${ctx}.meth.bedGraph"
  sorted_bg="wgbs/${RUN}_${ctx}.meth.sorted.bedGraph"
  out="$DIR/${mark}.bed"
  [ -s "$bg" ] || { echo "[tomato WGBS] missing $bg"; exit 1; }
  awk 'BEGIN{OFS="\t"} $1 !~ /^track/ {print $1,$2,$3,$4}' "$bg"     | sort -k1,1V -k2,2n > "$sorted_bg"
  bedtools map -sorted -g chrom.sizes -a windows.natsort.bed -b "$sorted_bg" -c 4 -o mean     | awk 'BEGIN{OFS="\t"}{v=$4; if(v==".") v=0; print $1,$2,$3,v}'     | sort -k1,1 -k2,2n > "$out"
done

"$PY" "$ROOT/code/tracks/metaprofile.py" \
  --dir "$DIR" \
  --sizes "$DIR/chrom.sizes" \
  --cen "$ROOT/data/centromeres/$SP.tsv" \
  --species "$SP" \
  --nbins 100 \
  --tracks mCG:mCG.bed,mCHG:mCHG.bed \
  --out "$DIR/methylation.profile.tsv"

awk 'BEGIN{FS=OFS="\t"} NR==1 || ($4!="mCG" && $4!="mCHG")' "$ROOT/data/profiles/$SP.tsv" > "$DIR/$SP.no_methyl.tsv"
tail -n +2 "$DIR/methylation.profile.tsv" >> "$DIR/$SP.no_methyl.tsv"
mv "$DIR/$SP.no_methyl.tsv" "$ROOT/data/profiles/$SP.tsv"

rm -f "$sorted" "${sorted}.bai"
rm -f "${fqs[@]}"
rm -f "${fqs[0]##*/}_C_to_T.fastq.gz" "${fqs[1]##*/}_G_to_A.fastq.gz"
rm -f windows.natsort.bed wgbs/${RUN}_CpG.meth.bedGraph wgbs/${RUN}_CHG.meth.bedGraph   wgbs/${RUN}_CpG.meth.sorted.bedGraph wgbs/${RUN}_CHG.meth.sorted.bedGraph
rm -rf bismark_genome
echo "[tomato WGBS] done: $DIR/mCG.bed $DIR/mCHG.bed and data/profiles/$SP.tsv updated"
