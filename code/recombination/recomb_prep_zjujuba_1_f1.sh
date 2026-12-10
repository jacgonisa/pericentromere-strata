#!/usr/bin/env bash
# Stage 1 of the jujube crossover re-calling: allele counts of every F1 at the parental SNP sites
# (scratch/recomb/zjujuba/sites.pos.gz from stage 0, recomb_prep_zjujuba_0_parents.sh).
#
# Per F1 run (ENA PRJNA877294, all runs except the parents SRR21452033 FJMS and SRR21452034 MJ5):
#   ENA https download (md5-checked, resumed, retried) -> minimap2 -ax sr (as the parents) -> MAPQ>=20, primary, dedup
#   -> bcftools mpileup -T sites.pos.gz -q 20 -Q 20 -a AD -> counts/<run>.tsv.gz (chrom, pos, ref, alts, AD; sites
#   with >= 1 read only) + counts/<run>.stats -> delete FASTQ and BAM -> done/<run>.done.
# A prefetcher downloads up to D runs at once and at most AHEAD runs ahead of the aligners (ENA gives ~2-10 MB/s
# per connection); P aligners take the downloaded runs in order, minimap2 -t T each (default 2 x 7: <= ~16 threads).
# Disk peak ~ AHEAD x 0.65 GB FASTQ + P x 0.6 GB BAM + sort temp, ~ 6 GB.
# Resumable: runs with done/<run>.done are skipped; partial downloads are resumed. Failed runs are retried in up to 3
# passes; still-failed runs are listed at the end (logs/<run>.log has the reason).
#
# usage: nohup bash scripts/recomb_prep_zjujuba_1_f1.sh [RUN ...] > scratch/recomb/zjujuba/logs/stage1.log 2>&1 &
#        (no RUN arguments = all 140 F1 runs; env P, T, D, AHEAD override the defaults)
set -uo pipefail
source /mnt/ssd-4tb/REVIEW/scripts/recomb_prep_zjujuba_lib.sh
cd "$W"; mkdir -p fastq bam counts done logs
make_ena_tsv
make_mm2_index
[ -s sites.pos.gz ] || { echo "run stage 0 first" >&2; exit 1; }
P=${P:-2}; T=${T:-7}; D=${D:-3}; AHEAD=${AHEAD:-6}

prefetch_one() {   # download one run into fastq/<run>/ and mark it .ready (or .failed)
  local run=$1
  [ -e done/$run.done ] && return 0
  [ -e fastq/$run/.ready ] && return 0
  # wait while too many downloaded runs are waiting for an aligner
  while [ "$(ls -d fastq/*/.ready 2>/dev/null | wc -l)" -ge "$AHEAD" ]; do sleep 20; done
  rm -f fastq/$run/.failed
  echo "[$(date +%F' '%T)] $run download start" >> logs/$run.log
  if fetch_run "$run" fastq/$run >> logs/$run.log 2>&1; then
    touch fastq/$run/.ready; echo "[$(date +%F' '%T)] $run downloaded" >> logs/$run.log
  else
    mkdir -p fastq/$run; touch fastq/$run/.failed; echo "[$(date +%F' '%T)] $run download FAILED" >> logs/$run.log
  fi
}

process_one() {    # wait for the download, align, count, clean up
  local run=$1 t=$2 log=logs/$1.log
  [ -e done/$run.done ] && return 0
  until [ -e fastq/$run/.ready ] || [ -e fastq/$run/.failed ]; do sleep 10; done
  [ -e fastq/$run/.failed ] && return 1
  {
    echo "[$(date +%F' '%T)] $run align start"
    align_run "$run" fastq/$run bam/$run.bam "$t" || { echo "$run align FAILED"; rm -rf bam/$run.bam* fastq/$run; return 1; }
    echo "[$(date +%F' '%T)] $run aligned"
    rm -rf fastq/$run
    "$BCFTOOLS" mpileup -f "$REF" -T sites.pos.gz -q 20 -Q 20 -a AD --skip-indels -d 500 -Ou bam/$run.bam 2>/dev/null \
      | "$BCFTOOLS" query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' | gzip -c > counts/$run.tsv.gz.tmp \
      || { echo "$run mpileup FAILED"; return 1; }
    mv counts/$run.tsv.gz.tmp counts/$run.tsv.gz
    {
      echo -e "run\t$run"
      grep -m1 "DUPLICATE TOTAL" bam/$run.markdup.log | awk '{print "duplicates_removed\t"$NF}'
      echo -e "mapped_q20_dedup_reads\t$("$SAMTOOLS" view -c bam/$run.bam)"
      echo -e "sites_covered\t$(zcat counts/$run.tsv.gz | wc -l)"
    } > counts/$run.stats
    mv bam/$run.mm2.log bam/$run.markdup.log logs/ 2>/dev/null
    rm -f bam/$run.bam bam/$run.bam.bai
    touch done/$run.done
    echo "[$(date +%F' '%T)] $run done"
  } >> "$log" 2>&1
}
export -f prefetch_one process_one fetch_run align_run
export W REF ENA_TSV MM2 MMI SAMTOOLS BCFTOOLS AHEAD

if [ $# -gt 0 ]; then runs=("$@")
else mapfile -t runs < <(awk -F'\t' 'NR>1 && $2!="FJMS" && $2!="MJ5" {print $1}' "$ENA_TSV" | sort); fi
echo "[$(date +%F' '%T)] stage 1: ${#runs[@]} runs, P=$P T=$T D=$D AHEAD=$AHEAD"
for pass in 1 2 3; do
  todo=(); for r in "${runs[@]}"; do [ -e done/$r.done ] || todo+=("$r"); done
  [ ${#todo[@]} -eq 0 ] && break
  echo "[$(date +%F' '%T)] pass $pass: ${#todo[@]} runs to do"
  rm -f fastq/*/.failed
  printf '%s\n' "${todo[@]}" | xargs -P "$D" -I{} bash -c 'prefetch_one {}' &
  pf=$!
  printf '%s\n' "${todo[@]}" | xargs -P "$P" -I{} bash -c \
    'process_one {} '"$T"' && echo "[$(date +%F" "%T)] {} ok" || echo "[$(date +%F" "%T)] {} FAILED (see logs/{}.log)"'
  wait $pf
done
left=(); for r in "${runs[@]}"; do [ -e done/$r.done ] || left+=("$r"); done
echo "[$(date +%F' '%T)] stage 1 finished: $(ls done | wc -l) done markers; not done: ${left[*]:-none}"
