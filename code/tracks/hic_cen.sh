#!/usr/bin/env bash
# Hi-C reads from ENA -> balanced contact matrix of one of our assemblies, to look for centromeres as inter-
# chromosomal contact hotspots (centromere clustering) and as the fold point of the intra-chromosomal pattern.
# Jacob, 2026-12-06: "and also check HiC map" (Marchantia); the same script serves the Anthoceros step later.
#   usage: THREADS=16 [NPAIRS=40000000] scripts/pericen_hic_cen.sh SP RUN
#   e.g.   scripts/pericen_hic_cen.sh mpolymorpha SRR13728992   (Tak-1 thallus in situ Hi-C, PRJNA692743)
#   out:   scratch/<SP>/hic_<RUN>/<RUN>.mcool (10, 50, 100 kb), stats; analysis: scripts/pericen_hic_cen.py
# Only the first NPAIRS read pairs are streamed from ENA (no full download). bwa mem -5SP; pairtools parse
# (MAPQ >= 30, walks-policy 5unique), sort, dedup; cooler cload pairs at 10 kb, zoomify + balance.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
SP=${1:?species}; RUN=${2:?run}; THREADS=${THREADS:-16}; NPAIRS=${NPAIRS:-40000000}
BWA=/home/jg2070/miniforge3/envs/ONT/bin/bwa; SAMTOOLS=/home/jg2070/miniforge3/envs/ONT/bin/samtools
PT=/home/jg2070/miniforge3/envs/porec_tools/bin/pairtools; COOLER=/home/jg2070/miniforge3/bin/cooler
DIR=$ROOT/scratch/$SP; W=$DIR/hic_$RUN; mkdir -p "$W"; cd "$W"
log() { echo "$(date '+%F %T') [$SP $RUN] $*"; }
cut -f1,2 "$DIR/genome.fa.fai" > genome.sizes
[ -s "$DIR/genome.fa.bwt" ] || { log "bwa index"; "$BWA" index "$DIR/genome.fa" > bwa_index.log 2>&1; }
# whole fastq files, resumed until they have ENA's byte count (streaming broke on dropped connections), then the
# first NPAIRS pairs are kept and the downloads deleted
mapfile -t FQ < <(curl -sS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$RUN&result=read_run&fields=fastq_ftp,fastq_bytes&format=tsv" \
                  | tail -n +2 | awk -F'\t' '{n=split($2,u,";"); split($3,b,";"); for(i=1;i<=n;i++) print u[i], b[i]}')
[ "${#FQ[@]}" -eq 2 ] || { log "expected 2 fastq files, got ${#FQ[@]}"; exit 1; }
for i in 1 2; do
  f=R$i.fq.gz; read -r u nb <<< "${FQ[$((i-1))]}"; raw=$(basename "$u")
  if [ ! -s "$f.done" ]; then
    for t in $(seq 1 40); do
      [ "$(stat -c %s "$raw" 2>/dev/null || echo 0)" = "$nb" ] && break
      log "download $raw (try $t)"; curl -sS -C - -o "$raw" "https://$u" || sleep 30
    done
    [ "$(stat -c %s "$raw")" = "$nb" ] || { log "download failed $raw"; exit 1; }
    (zcat "$raw" || true) | head -n $((NPAIRS * 4)) | gzip -1 > "$f"
    got=$(( $(zcat "$f" | wc -l) / 4 )); echo "$got" > "$f.done"; log "R$i: $got reads"; rm -f "$raw"
  fi
done
[ "$(cat R1.fq.gz.done)" = "$(cat R2.fq.gz.done)" ] || { log "R1/R2 read counts differ"; exit 1; }
if [ ! -s "$RUN.pairs.gz" ]; then
  log "bwa mem + pairtools"
  "$BWA" mem -5SP -t "$THREADS" "$DIR/genome.fa" R1.fq.gz R2.fq.gz 2> bwa.log \
    | "$PT" parse --min-mapq 30 --walks-policy 5unique --max-inter-align-gap 30 --nproc-in 4 --nproc-out 4 \
        --chroms-path genome.sizes \
    | "$PT" sort --nproc 8 --tmpdir "$W" \
    | "$PT" dedup --nproc-in 4 --nproc-out 4 --output-stats dedup.stats --output dedup.pairs.gz
  "$PT" select '(pair_type == "UU") or (pair_type == "UR") or (pair_type == "RU")' -o "$RUN.pairs.gz" dedup.pairs.gz
  rm -f dedup.pairs.gz
fi
if [ ! -s "$RUN.mcool" ]; then
  log "cooler"
  "$COOLER" cload pairs -c1 2 -p1 3 -c2 4 -p2 5 genome.sizes:10000 "$RUN.pairs.gz" "$RUN.10kb.cool"
  "$COOLER" zoomify -p "$THREADS" -r 10000,50000,100000 --balance -o "$RUN.mcool" "$RUN.10kb.cool"
fi
grep -E "^(total|total_nodups|cis|trans)\s" dedup.stats | tee "$ROOT/results/pericen_hic_${SP}_${RUN}_stats.txt" || true
rm -f R1.fq.gz R2.fq.gz
log "done -> $W/$RUN.mcool"
