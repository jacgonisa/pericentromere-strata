#!/usr/bin/env bash
# Build Solanum lycopersicum H3K9me2 ChIP-seq track from SRR24709431/30.
# Produces H3K9me2 window track and folds it into data/profiles/slycopersicum.tsv.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SP=slycopersicum
MARK=H3K9me2
RUNS="${RUNS:-SRR24709431,SRR24709430}"
THREADS="${THREADS:-12}"
DIR="$ROOT/scratch/$SP"
RAW="$ROOT/raw/$SP/h3k9me2"
LOG="$ROOT/logs/tomato_h3k9me2.log"
PY=python3


mkdir -p "$RAW" "$DIR/epi_reads" "$ROOT/logs"
cd "$DIR"

[ -s genome.fa ] || { echo "[tomato H3K9me2] need $DIR/genome.fa"; exit 1; }
[ -s windows.bed ] || { echo "[tomato H3K9me2] need $DIR/windows.bed"; exit 1; }
[ -s chrom.sizes ] || { echo "[tomato H3K9me2] need $DIR/chrom.sizes"; exit 1; }
[ -s "$ROOT/data/centromeres/$SP.tsv" ] || { echo "[tomato H3K9me2] need data/centromeres/$SP.tsv"; exit 1; }

if [ ! -f genome.fa.1.bt2 ] && [ ! -f genome.fa.1.bt2l ]; then
  echo "[tomato H3K9me2] building bowtie2 index" | tee -a "$LOG"
  bowtie2-build --threads "$THREADS" -q genome.fa genome.fa 2>&1 | tee -a "$LOG"
fi

ena_fastq_urls() {
  local run="$1"
  curl -sS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${run}&result=read_run&fields=fastq_ftp&format=tsv" \
    | tail -n +2 | cut -f2 | tr ';' ' '
}

fetch_fastq() {
  local url="$1"
  local out="$2"
  if [ ! -s "$out" ]; then
    echo "[tomato H3K9me2] downloading $(basename "$out")"
    curl -L -C - --retry 5 --retry-delay 10 "https://${url}" -o "$out"
  fi
}

bams=()
for run in ${RUNS//,/ }; do
  bam="epi_reads/${run}.${MARK}.bam"
  if [ -s "$bam" ]; then
    bams+=("$bam")
    continue
  fi
  urls="$(ena_fastq_urls "$run")"
  [ -n "$urls" ] || { echo "[tomato H3K9me2] no ENA FASTQ URLs for $run"; exit 1; }
  fqs=()
  for url in $urls; do
    fq="$RAW/$(basename "$url")"
    fetch_fastq "$url" "$fq"
    fqs+=("$fq")
  done
  [ "${#fqs[@]}" -ge 2 ] || { echo "[tomato H3K9me2] expected paired FASTQs for $run"; exit 1; }
  echo "[tomato H3K9me2] aligning $run" | tee -a "$LOG"
  bowtie2 -p "$THREADS" --no-unal -x genome.fa -1 "${fqs[0]}" -2 "${fqs[1]}" 2>"epi_reads/${run}.${MARK}.log" \
    | samtools view -b -f 0x2 - \
    | samtools sort -@ "$THREADS" -o "$bam" -
  samtools index "$bam"
  bams+=("$bam")
  rm -f "${fqs[@]}"
done

merged="epi_reads/${MARK}.merged.bam"
if [ "${#bams[@]}" -gt 1 ]; then
  samtools merge -f -@ "$THREADS" "$merged" "${bams[@]}"
else
  cp "${bams[0]}" "$merged"
fi
samtools index "$merged"
total="$(samtools view -c "$merged")"
echo "[tomato H3K9me2] aligned reads: $total" | tee -a "$LOG"
[ "$total" -gt 0 ] || { echo "[tomato H3K9me2] no aligned reads"; exit 1; }

samtools view -F 4 "$merged" \
  | awk -v W=200000 -v T="$total" 'BEGIN{FS=OFS="\t"}{b=int(($4-1)/W); key=$3 OFS b; c[key]++} END{while((getline < "windows.bed")>0){b=int($2/W); key=$1 OFS b; v=(key in c ? c[key] : 0); print $1,$2,$3,(v/T)*1e6}}' \
  > "$MARK.bed"

"$PY" "$ROOT/code/tracks/metaprofile.py" \
  --dir "$DIR" \
  --sizes "$DIR/chrom.sizes" \
  --cen "$ROOT/data/centromeres/$SP.tsv" \
  --species "$SP" \
  --nbins 100 \
  --tracks "$MARK:$MARK.bed" \
  --out "$DIR/$MARK.profile.tsv"

awk 'BEGIN{FS=OFS="\t"} NR==1 || $4!="H3K9me2"' "$ROOT/data/profiles/$SP.tsv" > "$DIR/$SP.no_h3k9me2.tsv"
tail -n +2 "$DIR/$MARK.profile.tsv" >> "$DIR/$SP.no_h3k9me2.tsv"
mv "$DIR/$SP.no_h3k9me2.tsv" "$ROOT/data/profiles/$SP.tsv"

echo "[tomato H3K9me2] done: $DIR/$MARK.bed and data/profiles/$SP.tsv updated"
