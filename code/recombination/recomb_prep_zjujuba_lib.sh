#!/usr/bin/env bash
# Shared functions for the jujube crossover re-calling (scripts/recomb_prep_zjujuba_*.sh); sourced, not run.
# Data: Yan F et al. 2022 Front Plant Sci 13:1001850, doi:10.3389/fpls.2022.1001850; ENA/SRA PRJNA877294
# (140 F1 of JMS2 (female, sample FJMS) x Jiaocheng 5 (male, sample MJ5), HiSeq 2500 150-bp PE WGS).
# Assembly: Dongzao T2T GCF_031755915.1 = scratch/zjujuba/genome.fa (12 chromosomes).

REPO=/mnt/ssd-4tb/REVIEW
W=$REPO/scratch/recomb/zjujuba            # working dir
REF=$REPO/scratch/zjujuba/genome.fa
ENA_TSV=$W/ena_files.tsv                  # ENA filereport (run, sample_alias, fastq_ftp, fastq_md5, fastq_bytes, base_count)
MM2=/home/jg2070/minimap2/minimap2
MMI=$W/mm2_sr.mmi
SAMTOOLS=/home/jg2070/miniforge3/envs/teltrack/bin/samtools
BCFTOOLS=/home/jg2070/miniforge3/envs/pggb074/bin/bcftools

make_ena_tsv() {
  [ -s "$ENA_TSV" ] && return 0
  curl -sS --retry 10 --retry-delay 30 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA877294&result=read_run&fields=run_accession,sample_alias,fastq_ftp,fastq_md5,fastq_bytes,base_count&format=tsv" \
    > "$ENA_TSV.tmp" && mv "$ENA_TSV.tmp" "$ENA_TSV"
}

# fetch_run RUN OUTDIR : download both mates over https with resume + retries, verify md5. Returns 1 on failure.
fetch_run() {
  local run=$1 out=$2 line urls md5s sizes i u m f try
  line=$(awk -F'\t' -v r="$run" '$1==r' "$ENA_TSV")
  [ -n "$line" ] || { echo "no ENA record for $run" >&2; return 1; }
  IFS=';' read -ra urls <<< "$(cut -f3 <<< "$line")"
  IFS=';' read -ra md5s <<< "$(cut -f4 <<< "$line")"
  IFS=';' read -ra sizes <<< "$(cut -f5 <<< "$line")"
  mkdir -p "$out"
  for i in "${!urls[@]}"; do
    u="https://${urls[$i]}"; m=${md5s[$i]}; f="$out/$(basename "${urls[$i]}")"
    for try in $(seq 1 12); do
      if [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "$m" ]; then break; fi
      # resume a partial file; restart from scratch only if it is full-size (or larger) but fails md5
      if [ -s "$f" ] && [ "$(stat -c %s "$f")" -ge "${sizes[$i]}" ]; then rm -f "$f"; fi
      local rc=0
      curl -sS -L -C - --retry 5 --retry-delay 20 --retry-connrefused --connect-timeout 60 \
        --speed-limit 50000 --speed-time 120 -o "$f" "$u" || rc=$?
      if [ $rc -ne 0 ]; then echo "[$(date +%F' '%T)] $run: curl exit $rc (try $try) on $f" >&2; sleep $((try * 10)); fi
    done
    [ "$(md5sum "$f" | cut -d' ' -f1)" = "$m" ] || { echo "$run: md5 mismatch after retries: $f" >&2; return 1; }
  done
  return 0
}

# minimap2 short-read index (built once, scratch/recomb/zjujuba/mm2_sr.mmi)
make_mm2_index() {
  [ -s "$MMI" ] || "$MM2" -x sr -t 4 -d "$MMI.tmp" "$REF" && { [ -s "$MMI" ] || mv "$MMI.tmp" "$MMI"; }
}

# align_run RUN FQDIR BAM THREADS : minimap2 -ax sr, keep MAPQ>=20 primary mapped, fixmate, sort, drop duplicates.
# (minimap2 rather than bowtie2: ~2.2x less CPU on a 100k-pair test, more MAPQ>=20 reads; the machine is shared.)
align_run() {
  local run=$1 fq=$2 bam=$3 t=$4 tmp
  tmp=$(dirname "$bam")/tmp_$run; mkdir -p "$tmp"
  "$MM2" -ax sr -t "$t" -R "@RG\tID:$run\tSM:$run" "$MMI" "$fq/${run}_1.fastq.gz" "$fq/${run}_2.fastq.gz" \
      2> "$(dirname "$bam")/$run.mm2.log" \
    | "$SAMTOOLS" view -u -q 20 -F 0x904 - \
    | "$SAMTOOLS" fixmate -m -u - - \
    | "$SAMTOOLS" sort -u -m 1500M -@ 2 -T "$tmp/s" - \
    | "$SAMTOOLS" markdup -r -s -@ 2 - "$bam" 2> "$(dirname "$bam")/$run.markdup.log" \
    && "$SAMTOOLS" index "$bam"
  local rc=$?
  rm -rf "$tmp"
  return $rc
}
