#!/usr/bin/env bash
# Build an epigenetic meta-profile track for one species/mark.
#   epi_track.sh <sp> <mark> <chip|srna> <SRR[,SRR2,...]>   # align reads
#   epi_track.sh <sp> <mark> bigwig     <url-or-path>       # bin a published bigWig
#
# Writes scratch/<sp>/<mark>.bed = per-window value over the species' windows.bed.
# PREFER bigwig when a track is already published ON THE SAME ASSEMBLY we plot
# (seconds, no alignment) -- aligning 30M+ reads to a multi-Gb TE-rich genome is
# the slow fallback. ChIP: bowtie2 (single/paired auto). siRNA: trim+23-25nt+multimap.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=python3

SP="${1:?sp}"; MARK="${2:?mark}"; TYPE="${3:?chip|srna|bigwig}"; SRRS="${4:?SRR list or bigWig url/path}"
DIR="$ROOT/scratch/$SP"; cd "$DIR"
[ -f windows.bed ] || { echo "need $DIR/windows.bed"; exit 1; }
THREADS=${THREADS:-12}                   # was 6; alignment is the bottleneck on big genomes

# ---- bigWig mode: bin a published track directly (no alignment) ------------
if [ "$TYPE" = "bigwig" ]; then
  mkdir -p epi_reads; bw="epi_reads/$MARK.bw"
  if [ ! -s "$bw" ]; then
    if [ -f "$SRRS" ]; then cp "$SRRS" "$bw"; else wget -q "$SRRS" -O "$bw" || curl -sSL "$SRRS" -o "$bw"; fi
  fi
  "$PY" "$ROOT/scripts/tracks/bin_bigwig.py" "$bw" windows.bed | sort -k1,1 -k2,2n > "$MARK.bed"
  echo "[$SP/$MARK] binned bigWig -> $DIR/$MARK.bed ($(wc -l < "$MARK.bed") windows)"
  exit 0
fi

[ -f genome.fa ] || { echo "need $DIR/genome.fa (re-run run_species.sh $SP --keep-fasta)"; exit 1; }

# ---- bowtie2 index (cached) ----------------------------------------------
if [ ! -f genome.fa.1.bt2 ] && [ ! -f genome.fa.1.bt2l ]; then
  echo "[$SP] building bowtie2 index..."; bowtie2-build --threads $THREADS -q genome.fa genome.fa
fi

mkdir -p epi_reads
ena_fastq () {  # echo space-separated fastq ftp urls for an accession
  # filereport always prepends run_accession, so fastq_ftp is column 2
  curl -sS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$1&result=read_run&fields=fastq_ftp&format=tsv" \
    2>/dev/null | tail -n +2 | cut -f2 | tr ';' ' '
}

bams=()
for srr in ${SRRS//,/ }; do
  bam="epi_reads/$srr.$MARK.bam"
  if [ -f "$bam" ]; then bams+=("$bam"); continue; fi
  urls=$(ena_fastq "$srr"); echo "[$SP/$MARK] $srr -> $urls"
  fqs=(); for u in $urls; do f="epi_reads/$(basename "$u")"; [ -f "$f" ] || wget -q "https://$u" -O "$f" 2>/dev/null || wget -q "ftp://$u" -O "$f"; fqs+=("$f"); done

  if [ "$TYPE" = "srna" ]; then
    # adapter-trim + size-select 23-25 nt, then multi-mapping bowtie2
    tr=epi_reads/$srr.trim.fq.gz
    cutadapt -j $THREADS -a AGATCGGAAGAGC -m 23 -M 25 --quiet -o "$tr" "${fqs[0]}" || \
      cutadapt -j $THREADS -a TGGAATTCTCGG -m 23 -M 25 --quiet -o "$tr" "${fqs[0]}"
    bowtie2 -p $THREADS -k 50 --no-unal -x genome.fa -U "$tr" 2>"epi_reads/$srr.log" \
      | samtools sort -@ $THREADS -o "$bam" -
  elif [ "${#fqs[@]}" -ge 2 ]; then
    bowtie2 -p $THREADS --no-unal -x genome.fa -1 "${fqs[0]}" -2 "${fqs[1]}" 2>"epi_reads/$srr.log" \
      | samtools view -b -f 0x2 - | samtools sort -@ $THREADS -o "$bam" -
  else
    bowtie2 -p $THREADS --no-unal -x genome.fa -U "${fqs[0]}" 2>"epi_reads/$srr.log" \
      | samtools sort -@ $THREADS -o "$bam" -
  fi
  samtools index "$bam"; bams+=("$bam")
  rm -f "${fqs[@]}" epi_reads/$srr.trim.fq.gz   # free disk
done

# ---- merge + per-window CPM coverage --------------------------------------
merged=epi_reads/$MARK.merged.bam
if [ "${#bams[@]}" -gt 1 ]; then samtools merge -f -@ $THREADS "$merged" "${bams[@]}"; else cp "${bams[0]}" "$merged"; fi
total=$(samtools view -c "$merged"); echo "[$SP/$MARK] aligned reads: $total"
header_sizes="epi_reads/$MARK.bam_header.sizes"
samtools view -H "$merged" \
  | awk 'BEGIN{FS=OFS="\t"} /^@SQ/{sn=""; ln=""; for(i=1;i<=NF;i++){if($i ~ /^SN:/) sn=substr($i,4); if($i ~ /^LN:/) ln=substr($i,4)} if(sn!="" && ln!="") print sn,ln}' \
  > "$header_sizes"
bedtools coverage -sorted -g "$header_sizes" -a windows.bed -b "$merged" -counts \
  | awk -v T="$total" 'BEGIN{OFS="\t"}{print $1,$2,$3,($4/T)*1e6}' \
  | sort -k1,1 -k2,2n > "$MARK.bed"
echo "[$SP/$MARK] wrote $DIR/$MARK.bed"
