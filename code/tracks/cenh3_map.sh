#!/usr/bin/env bash
# Map published CENH3 ChIP-seq (and its input) from ENA onto one of our assemblies and call one centromere per
# chromosome from the ChIP/input enrichment (scripts/pericen_cenh3_call.py). Jacob, 2026-12-05: "for potato and
# brachypodium do that CENH3 mapping".
#   usage: THREADS=8 scripts/pericen_cenh3_map.sh SP CHIP_RUN[,RUN2] INPUT_RUN[,RUN2]|none
#          (none: no input run; a flat input is used. Reads already in scratch/<SP>/cenh3/fastq/ are used as they are)
#   e.g.   scripts/pericen_cenh3_map.sh stuberosum_t2t DRR1105411,DRR1105412 DRR1105413   (HuaShu4 -> Desiree hap2)
#          scripts/pericen_cenh3_map.sh bdistachyon SRR12547028 SRR12547034               (Bd21 -> Bd21 v3.0)
#   out:   scratch/<SP>/cenh3/{CENH3,INPUT}.bam, bins_10kb.tsv; results/pericen_cenh3/<SP>/{bins.tsv,calls.tsv}
# bowtie2 defaults, proper pairs kept; every read kept (MAPQ >= 0) because satellite centromeres are multi-copy,
# and a MAPQ >= 10 count kept alongside so repeatless centromeres can be checked on unique reads.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
SP=${1:?species}; CHIP=${2:?chip runs}; INPUT=${3:?input runs}; THREADS=${THREADS:-8}; BIN=${BIN:-10000}
source /home/jg2070/miniforge3/etc/profile.d/conda.sh; conda activate ONT
export PATH="/home/jg2070/miniforge3/envs/teltrack/bin:$PATH"
DIR=$ROOT/scratch/$SP; W=$DIR/cenh3; OUT=$ROOT/results/pericen_cenh3/$SP; mkdir -p "$W" "$OUT"
log() { echo "$(date '+%F %T') [$SP] $*"; }
[ -s "$DIR/genome.fa" ] || { echo "missing $DIR/genome.fa"; exit 1; }
if [ ! -f "$DIR/genome.fa.1.bt2" ] && [ ! -f "$DIR/genome.fa.1.bt2l" ]; then
  log "bowtie2 index"; bowtie2-build --threads "$THREADS" -q "$DIR/genome.fa" "$DIR/genome.fa"
fi
ena_fastq() { curl -sS --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$1&result=read_run&fields=fastq_ftp,fastq_bytes&format=tsv" \
  | tail -n +2 | awk -F'\t' '{n=split($2,u,";"); split($3,b,";"); for(i=1;i<=n;i++) print u[i], b[i]}'; }
dl() {  # URL BYTES FILE: retry until the file has ENA's byte count (the EBI server refuses connections at times)
  local u=$1 n=$2 f=$3 t
  for t in $(seq 1 30); do
    [ "$(stat -c %s "$f" 2>/dev/null || echo 0)" = "$n" ] && return 0
    log "download $u (try $t)"; curl -sS -C - -o "$f" "https://$u" || sleep 60
  done
  [ "$(stat -c %s "$f" 2>/dev/null || echo 0)" = "$n" ] || { log "download failed: $u"; exit 1; }
}

map_runs() {  # MARK RUNS -> $W/MARK.bam
  local mark=$1 runs=$2 bams=() r
  for r in ${runs//,/ }; do
    local bam=$W/$r.bam
    if [ ! -s "$bam.bai" ]; then
      local fqs=() u keep=0
      # reads downloaded by hand (GSA runs: this machine cannot reach download.cncb.ac.cn) are used from
      # $W/fastq/<RUN>_r1.fq.gz + _r2.fq.gz (or _1/_2.fastq.gz) and kept; otherwise fetched from ENA and deleted
      for pair in "_r1.fq.gz _r2.fq.gz" "_1.fastq.gz _2.fastq.gz" "_1.fq.gz _2.fq.gz"; do
        set -- $pair
        if [ -s "$W/fastq/$r$1" ] && [ -s "$W/fastq/$r$2" ]; then fqs=("$W/fastq/$r$1" "$W/fastq/$r$2"); keep=1; break; fi
      done
      if [ "$keep" = 0 ]; then
        while read -r u n; do
          local f=$W/$(basename "$u"); dl "$u" "$n" "$f"; fqs+=("$f")
        done < <(ena_fastq "$r")
      fi
      [ "${#fqs[@]}" -eq 2 ] || { log "$r: expected 2 fastq files, got ${#fqs[@]}"; exit 1; }
      log "map $r ($mark)"
      bowtie2 -p "$THREADS" --no-unal -x "$DIR/genome.fa" -1 "${fqs[0]}" -2 "${fqs[1]}" 2> "$W/$r.bowtie2.log" \
        | samtools view -b -f 0x2 - | samtools sort -@ 4 -m 1G -o "$bam" -
      samtools index "$bam"; [ "$keep" = 1 ] || rm -f "${fqs[@]}"
    fi
    bams+=("$bam")
  done
  if [ "${#bams[@]}" -gt 1 ]; then samtools merge -f -@ 4 "$W/$mark.bam" "${bams[@]}"; else cp "${bams[0]}" "$W/$mark.bam"; fi
  samtools index "$W/$mark.bam"
}
map_runs CENH3 "$CHIP"
[ "$INPUT" = none ] || map_runs INPUT "$INPUT"

log "bin counts (${BIN} bp; all reads and MAPQ >= 10)"
cut -f1,2 "$DIR/genome.fa.fai" > "$W/genome.sizes"
bedtools makewindows -g "$W/genome.sizes" -w "$BIN" > "$W/bins.bed"   # genome (fai) order, as the BAMs
for m in CENH3 $([ "$INPUT" = none ] || echo INPUT); do
  bedtools coverage -sorted -g "$W/genome.sizes" -counts -a "$W/bins.bed" \
    -b <(samtools view -b -F 0x80 "$W/$m.bam") | cut -f4 > "$W/$m.q0"        # first mates only = fragments
  bedtools coverage -sorted -g "$W/genome.sizes" -counts -a "$W/bins.bed" \
    -b <(samtools view -b -F 0x80 -q 10 "$W/$m.bam") | cut -f4 > "$W/$m.q10"
done
if [ "$INPUT" = none ]; then   # no input published: a flat input, so enrichment is relative to the genome-wide mean
  awk '{print 1}' "$W/bins.bed" > "$W/INPUT.q0"; cp "$W/INPUT.q0" "$W/INPUT.q10"; INPUT=""
fi
{ echo -e "chrom\tstart\tend\tchip\tinput\tchip_q10\tinput_q10"
  paste "$W/bins.bed" "$W/CENH3.q0" "$W/INPUT.q0" "$W/CENH3.q10" "$W/INPUT.q10"; } > "$OUT/bins.tsv"
for r in ${CHIP//,/ } ${INPUT//,/ }; do echo "$r $(tail -1 "$W/$r.bowtie2.log")"; done > "$OUT/alignment_rates.txt"
log "call"
/home/jg2070/miniforge3/bin/python3 "$ROOT/scripts/pericen_cenh3_call.py" "$OUT/bins.tsv" "$OUT/calls.tsv" \
  --old "$ROOT/config/centromeres/$SP.tsv"
log "done -> $OUT"
