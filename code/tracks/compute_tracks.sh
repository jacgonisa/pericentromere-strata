#!/usr/bin/env bash
# Generic per-species track computation -> data/profiles/<SP>.tsv
# Driven by environment variables (see config block in run_species.sh).
#
# Required inputs in $DIR:
#   genome.fa            nuclear chromosomes only, indexed (.fai)
#   genes.gff3.gz | genes.bed
#   TE source: te.gff3.gz (TE_MODE=gff) OR soft-masked genome.fa (TE_MODE=softmask)
#
# Env vars:
#   SP DIR W TE_MODE [TE_GFF] CENSAT_PMIN CENSAT_PMAX CEN_MODE GENE_FEAT
set -euo pipefail
: "${SP:?}"; : "${DIR:?}"; : "${W:=50000}"; : "${TE_MODE:=softmask}"
: "${CENSAT_PMIN:=140}"; : "${CENSAT_PMAX:=210}"; : "${CEN_MODE:=auto}"
: "${GENE_FEAT:=gene}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY="${PY:-python3}"   # base env has numpy/pandas/pysam
cd "$DIR"

echo "[$SP] window=$W TE_MODE=$TE_MODE CEN_MODE=$CEN_MODE"
[ -f genome.fa.fai ] || samtools faidx genome.fa
cut -f1,2 genome.fa.fai > chrom.sizes
bedtools makewindows -g chrom.sizes -w "$W" | sort -k1,1 -k2,2n > windows.bed

# ---- GC -------------------------------------------------------------------
bedtools nuc -fi genome.fa -bed windows.bed 2>/dev/null | tail -n +2 \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$5}' | sort -k1,1 -k2,2n > gc.bed

# ---- gene density ---------------------------------------------------------
if [ ! -f genes.bed ]; then
  zcat -f genes.gff3.gz | awk -F'\t' -v gf="$GENE_FEAT" \
    '$3==gf{print $1"\t"$4-1"\t"$5}' | sort -k1,1 -k2,2n > genes.bed
fi
bedtools coverage -a windows.bed -b genes.bed 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > genecov.bed

# ---- TE / repeat density --------------------------------------------------
if [ "$TE_MODE" = "gff" ]; then
  zcat -f "${TE_GFF:-te.gff3.gz}" \
    | awk -F'\t' 'NF>=8 && $3!~/target_site_duplication|long_terminal_repeat|repeat_region|similarity/ {print $1"\t"$4-1"\t"$5}' \
    | sort -k1,1 -k2,2n | bedtools merge -i - > te.bed
  bedtools coverage -a windows.bed -b te.bed 2>/dev/null \
    | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > tecov.bed
elif [ "$TE_MODE" = "fastan" ]; then
  # Repeat track straight from FasTAN tandem arrays (all periods) -- no slow
  # windowmasker. Fast on multi-Gb genomes (maize 2.2 Gb in minutes). Captures the
  # tandem heterochromatin (centromeric satellite + knobs / minor satellites);
  # the centromeric-satellite BAND is still split out separately as the satellite
  # track below. (Dispersed-LTR-only centromeres should use softmask instead.)
  FA="${FASTAN:-FasTAN}"; TB="${TANBED:-tanbed}"
  if [ ! -s tan_arrays.bed ]; then
    "$FA" -T8 genome.fa tan 2>fastan.log
    "$TB" tan.1aln 2>/dev/null \
      | awk -F'\t' 'BEGIN{OFS="\t"}{split($1,a," "); print a[1],$2,$3,$4,$5}' > tan_arrays.bed
  fi
  cut -f1,2,3 tan_arrays.bed | sort -k1,1 -k2,2n | bedtools merge -i - > allrep.bed
  bedtools coverage -a windows.bed -b allrep.bed 2>/dev/null \
    | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > tecov.bed
else
  # fast per-window lowercase (soft-mask) fraction; scales to multi-Gb genomes
  "$PY" "$ROOT/code/tracks/softmask_windows.py" genome.fa windows.bed \
    | sort -k1,1 -k2,2n > tecov.bed
fi

# ---- satellite density (FasTAN: Gene Myers' fast tandem repeat finder) -----
# The "satellite content" track is the CENTROMERIC satellite: tandem arrays whose
# monomer period matches the species' centromeric satellite (CEN180 178, CentO
# 155, CentC 156, CentBr ~176 ...). Restricting to that band keeps the signal
# centromere-specific (e.g. excludes telomere period-7 and the 180 bp maize knob).
# FasTAN is ~100x faster than TRF and handles megabase arrays TRF chokes on.
FASTAN="${FASTAN:-FasTAN}"
TANBED="${TANBED:-tanbed}"
# Decide whether to produce a satellite track at all. We run/keep FasTAN for
# satellite species (CEN_MODE auto/repeatpeak) AND for any species that already
# has a cached tan_arrays.bed (e.g. the T2T-upgraded or non-T2T relatives where
# the satellite is collapsed-but-present, lyrata/brachypodium). Truly "naked"
# species (Chlamy, bryophytes) never get FasTAN run -> no cache -> track = 0.
if [ ! -s tan_arrays.bed ] && { [ "${CEN_MODE}" = "auto" ] || [ "${CEN_MODE}" = "repeatpeak" ]; } \
   && [ -f genome.fa ]; then
  "$FASTAN" -T8 genome.fa tan 2>fastan.log
  "$TANBED" tan.1aln 2>/dev/null \
    | awk -F'\t' 'BEGIN{OFS="\t"}{split($1,a," "); print a[1],$2,$3,$4,$5}' > tan_arrays.bed
fi
if [ -s tan_arrays.bed ]; then            # satellite band coverage (CEN mode-independent)
  awk -v lo="$CENSAT_PMIN" -v hi="$CENSAT_PMAX" '$4>=lo && $4<=hi' tan_arrays.bed \
    | sort -k1,1 -k2,2n | cut -f1,2,3 | bedtools merge -i - > censat.bed
  bedtools coverage -a windows.bed -b censat.bed 2>/dev/null \
    | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > satcov.bed
  cp satcov.bed censatcov.bed
else
  # naked / satellite-free species: no centromeric satellite array (track = 0)
  awk 'BEGIN{OFS="\t"}{print $1,$2,$3,0}' windows.bed > satcov.bed
  cp satcov.bed censatcov.bed
fi

# ---- centromere coordinates ----------------------------------------------
# satellite species: CEN = centromeric-satellite array (independent signal).
# satellite-free species: CEN = gene-density minimum (the gene-poor core); the
#   TE/satellite/GC gradients then remain independent diagnostics.
CENFILE="$ROOT/data/centromeres/$SP.tsv"
if [ "$CEN_MODE" = "auto" ]; then
  "$PY" "$ROOT/code/tracks/call_cen.py" --signal censatcov.bed --frac 0.25 > "$CENFILE"
  echo "[$SP] CEN from centromeric satellite:"; cat "$CENFILE"
elif [ "$CEN_MODE" = "hetero" ]; then
  # satellite-free centromeres: locate the pericentromeric heterochromatin peak
  # = TE-rich AND gene-poor (excludes gene-rich subtelomeric repeat). For naked
  # species this signal is weak/flat -> CEN ill-defined -> flat profile (correct).
  paste tecov.bed genecov.bed | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4*(1-$8)}' > hetero.bed
  "$PY" "$ROOT/code/tracks/call_cen.py" --signal hetero.bed --frac 0.55 --smooth 5 > "$CENFILE"
  echo "[$SP] CEN from heterochromatin peak (TE-rich x gene-poor):"; cat "$CENFILE"
elif [ "$CEN_MODE" = "genemin" ]; then
  # signal = gene-poorness = 1 - gene_fraction ; peak = broadest gene desert
  awk 'BEGIN{OFS="\t"}{print $1,$2,$3,1-$4}' genecov.bed > genepoor.bed
  "$PY" "$ROOT/code/tracks/call_cen.py" --signal genepoor.bed --frac 0.85 --smooth 5 > "$CENFILE"
  echo "[$SP] CEN from gene-density minimum:"; cat "$CENFILE"
fi
[ -s "$CENFILE" ] || { echo "[$SP] ERROR: no centromere file $CENFILE"; exit 1; }

# ---- fold into TEL->CEN meta-profile -------------------------------------
"$PY" "$ROOT/code/tracks/metaprofile.py" --dir "$DIR" --sizes chrom.sizes \
  --cen "$CENFILE" --species "$SP" --nbins 100 \
  --tracks "gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed" \
  --out "$ROOT/data/profiles/$SP.tsv"
echo "[$SP] wrote data/profiles/$SP.tsv"
