#!/usr/bin/env bash
# Bisulfite reads from ENA -> CG/CHG/CHH methylation in 10-kb and 100-kb windows of one of our assemblies, to look
# for the centromere as a local drop (or peak) in non-CG methylation. Jacob, 2026-12-06: "for marchantia please
# perhaps use also epigenetic information? like look for drops in mCHG or mCHH".
#   usage: THREADS=16 [NONDIR=1] [CLIP=10] scripts/pericen_wgbs_ena.sh SP RUN
#   e.g.   scripts/pericen_wgbs_ena.sh mpolymorpha SRR24909456   (Tak-1 WT 2-week thalli, T-WGBS, PRJNA983345)
#   out:   scratch/<SP>/wgbs_<RUN>/ (BAM, MethylDackel bedGraphs), results/pericen_wgbs/<SP>/<RUN>_{10kb,100kb}.tsv
#          (chrom, start, end, mCG, mCHG, mCHH, nCG, nCHG, nCHH = mean fraction and number of covered cytosines)
# fastp trims adapters and CLIP bp from the 5' end of both reads (Tn5 / end-repair bias of T-WGBS); Bismark with
# bowtie2, directional unless NONDIR=1; deduplicate_bismark; MethylDackel extract --CHG --CHH, sites with >= 3 reads.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
SP=${1:?species}; RUN=${2:?run}; THREADS=${THREADS:-16}; CLIP=${CLIP:-10}
source /home/jg2070/miniforge3/etc/profile.d/conda.sh; conda activate wgbs
FASTP=/home/jg2070/miniforge3/envs/ONT/bin/fastp; BT=/home/jg2070/miniforge3/envs/teltrack/bin/bedtools
DIR=$ROOT/scratch/$SP; W=$DIR/wgbs_$RUN; OUT=$ROOT/results/pericen_wgbs/$SP; mkdir -p "$W" "$OUT"
log() { echo "$(date '+%F %T') [$SP $RUN] $*"; }
cd "$W"
if [ ! -d "$DIR/bismark_genome/Bisulfite_Genome" ]; then
  log "bismark genome"; mkdir -p "$DIR/bismark_genome"; ln -sf "$DIR/genome.fa" "$DIR/bismark_genome/genome.fa"
  bismark_genome_preparation --bowtie2 --parallel 4 "$DIR/bismark_genome" > bismark_prep.log 2>&1
fi
fq=()
while read -r u n; do
  f=$(basename "$u"); fq+=("$f")
  for t in $(seq 1 30); do
    [ "$(stat -c %s "$f" 2>/dev/null || echo 0)" = "$n" ] && break
    log "download $f (try $t)"; curl -sS -C - -o "$f" "https://$u" || sleep 60
  done
  [ "$(stat -c %s "$f")" = "$n" ] || { log "download failed $f"; exit 1; }
done < <(curl -sS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$RUN&result=read_run&fields=fastq_ftp,fastq_bytes&format=tsv" \
         | tail -n +2 | awk -F'\t' '{n=split($2,u,";"); split($3,b,";"); for(i=1;i<=n;i++) print u[i], b[i]}')
[ "${#fq[@]}" -eq 2 ] || { log "expected paired reads, got ${#fq[@]} files"; exit 1; }
if [ ! -s trim_1.fq.gz ]; then
  log "fastp"; "$FASTP" -i "${fq[0]}" -I "${fq[1]}" -o trim_1.fq.gz -O trim_2.fq.gz --detect_adapter_for_pe \
    --trim_front1 "$CLIP" --trim_front2 "$CLIP" -l 30 -w 8 -j fastp.json -h fastp.html > fastp.log 2>&1
fi
BAM=${RUN}.dedup.sorted.bam
if [ ! -s "$BAM.bai" ]; then
  log "bismark"; dir=(); [ "${NONDIR:-0}" = 1 ] && dir=(--non_directional)
  bismark --genome "$DIR/bismark_genome" --bowtie2 "${dir[@]}" -p "$THREADS" -1 trim_1.fq.gz -2 trim_2.fq.gz \
    --basename "$RUN" -o . > bismark.log 2>&1
  deduplicate_bismark -p --bam "${RUN}_pe.bam" > dedup.log 2>&1
  samtools sort -@ 8 -m 1G -o "$BAM" "${RUN}_pe.deduplicated.bam"; samtools index "$BAM"
  rm -f "${RUN}_pe.bam" "${RUN}_pe.deduplicated.bam"
fi
grep -h -E "Mapping efficiency|Total number duplicated" "${RUN}_PE_report.txt" "${RUN}_pe.deduplication_report.txt" 2>/dev/null | tee "$OUT/${RUN}_mapping.txt"
if [ ! -s "${RUN}_CHH.bedGraph" ]; then
  log "MethylDackel"; MethylDackel extract --CHG --CHH --minDepth 3 -@ "$THREADS" -o "$RUN" "$DIR/genome.fa" "$BAM" > md.log 2>&1
fi
for w in 10000 100000; do
  lab=$((w / 1000))kb
  "$BT" makewindows -g <(cut -f1,2 "$DIR/genome.fa.fai") -w $w | sort -k1,1 -k2,2n > win_$lab.bed
  cols=()
  for c in CpG CHG CHH; do
    tail -n +2 "${RUN}_$c.bedGraph" | sort -k1,1 -k2,2n > s_$c.bg
    "$BT" map -a win_$lab.bed -b s_$c.bg -c 4,4 -o mean,count | awk 'BEGIN{OFS="\t"}{m=($4=="."?"NA":$4/100); print m,$5}' > m_$c.tsv
  done
  { echo -e "chrom\tstart\tend\tmCG\tmCHG\tmCHH\tnCG\tnCHG\tnCHH"
    paste win_$lab.bed <(cut -f1 m_CpG.tsv) <(cut -f1 m_CHG.tsv) <(cut -f1 m_CHH.tsv) \
          <(cut -f2 m_CpG.tsv) <(cut -f2 m_CHG.tsv) <(cut -f2 m_CHH.tsv); } > "$OUT/${RUN}_$lab.tsv"
done
rm -f s_*.bg m_*.tsv trim_?.fq.gz "${fq[@]}"
log "done -> $OUT"
