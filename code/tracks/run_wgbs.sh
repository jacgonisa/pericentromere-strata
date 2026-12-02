#!/usr/bin/env bash
# Generic WGBS -> mCG window track, folded TEL->CEN into data/profiles/<sp>.tsv.
# Usage: run_wgbs.sh <sp> <run>        (optional env: THREADS, SUB=<read-pairs to keep>)
# Generalised from run_tomato_wgbs.sh. ponytail: one script for all species.
set -euo pipefail
SP="${1:?sp}"; RUN="${2:?run}"; THREADS="${THREADS:-12}"; SUB="${SUB:-0}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DIR="$ROOT/scratch/$SP"; RAW="$ROOT/raw/$SP/methylation"; LOG="$ROOT/logs/${SP}_wgbs.log"
PY=python3
mkdir -p "$RAW" "$DIR/wgbs" "$ROOT/logs"; cd "$DIR"
for f in genome.fa windows.bed chrom.sizes; do [ -s "$f" ] || { echo "[$SP WGBS] need $DIR/$f"; exit 1; }; done
[ -s "$ROOT/data/centromeres/$SP.tsv" ] || { echo "[$SP WGBS] need data/centromeres/$SP.tsv"; exit 1; }

urls=$(curl -sS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${RUN}&result=read_run&fields=fastq_ftp&format=tsv" | tail -n +2 | cut -f2 | tr ';' ' ')
[ -n "$urls" ] || { echo "[$SP WGBS] no FASTQ urls for $RUN"; exit 1; }
fqs=(); for u in $urls; do fq="$RAW/$(basename "$u")"; [ -s "$fq" ] || curl -L -C - --retry 5 --retry-delay 10 "https://${u}" -o "$fq"; fqs+=("$fq"); done
[ "${#fqs[@]}" -ge 2 ] || { echo "[$SP WGBS] expected paired FASTQs"; exit 1; }
if [ "$SUB" -gt 0 ]; then
  echo "[$SP WGBS] subsampling to $SUB pairs" | tee -a "$LOG"
  seqkit head -n "$SUB" "${fqs[0]}" -o "$RAW/r1.sub.fq.gz"; seqkit head -n "$SUB" "${fqs[1]}" -o "$RAW/r2.sub.fq.gz"
  fqs=("$RAW/r1.sub.fq.gz" "$RAW/r2.sub.fq.gz")
fi

mkdir -p bismark_genome; ln -sf ../genome.fa bismark_genome/genome.fa
[ -d bismark_genome/Bisulfite_Genome ] || bismark_genome_preparation --bowtie2 --parallel "$THREADS" bismark_genome 2>&1 | tee -a "$LOG"
sorted="wgbs/${RUN}_bismark.sorted.bam"
if [ ! -s "$sorted" ]; then
  [ -s "wgbs/${RUN}_bismark_pe.bam" ] || bismark --genome bismark_genome --bowtie2 --gzip -p "$THREADS" \
    -1 "${fqs[0]}" -2 "${fqs[1]}" --basename "${RUN}_bismark" -o wgbs 2>&1 | tee -a "$LOG"
  samtools sort -@ "$THREADS" -o "$sorted" "wgbs/${RUN}_bismark_pe.bam"; samtools index "$sorted"
  rm -f "wgbs/${RUN}_bismark_pe.bam"
fi

[ -s "wgbs/${RUN}_CpG.meth.bedGraph" ] || MethylDackel extract --mergeContext --fraction -@ "$THREADS" \
  -o "wgbs/${RUN}" genome.fa "$sorted" 2>&1 | tee -a "$LOG"
sort -k1,1V -k2,2n windows.bed > windows.natsort.bed
bg="wgbs/${RUN}_CpG.meth.bedGraph"
awk 'BEGIN{OFS="\t"} $1 !~ /^track/ {print $1,$2,$3,$4}' "$bg" | sort -k1,1V -k2,2n > "wgbs/${RUN}_CpG.sorted.bg"
bedtools map -sorted -g chrom.sizes -a windows.natsort.bed -b "wgbs/${RUN}_CpG.sorted.bg" -c 4 -o mean \
  | awk 'BEGIN{OFS="\t"}{v=$4; if(v==".") v=0; print $1,$2,$3,v}' | sort -k1,1 -k2,2n > "$DIR/mCG.bed"

"$PY" "$ROOT/code/tracks/metaprofile.py" --dir "$DIR" --sizes "$DIR/chrom.sizes" \
  --cen "$ROOT/data/centromeres/$SP.tsv" --species "$SP" --nbins 100 \
  --tracks mCG:mCG.bed --out "$DIR/mCG.profile.tsv"
awk 'BEGIN{FS=OFS="\t"} NR==1 || $4!="mCG"' "$ROOT/data/profiles/$SP.tsv" > "$DIR/$SP.nomcg.tsv"
tail -n +2 "$DIR/mCG.profile.tsv" >> "$DIR/$SP.nomcg.tsv"
mv "$DIR/$SP.nomcg.tsv" "$ROOT/data/profiles/$SP.tsv"
rm -f "$sorted" "${sorted}.bai" windows.natsort.bed "wgbs/${RUN}_CpG.sorted.bg" "$RAW/r1.sub.fq.gz" "$RAW/r2.sub.fq.gz"
rm -rf bismark_genome
echo "[$SP WGBS] done -> $DIR/mCG.bed + data/profiles/$SP.tsv"
