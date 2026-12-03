#!/usr/bin/env bash
# EDTA 2.3.0 (Ou et al. 2019) on one genome that has no classified TE annotation of its own (first finished:
# Chlorella sorokiniana). Container: bioconda quay.io/biocontainers/edta:2.3.0--hdfd78af_0 as a Singularity/Apptainer
# image ($SIF). It needs two fixes:
#   - its TIR-Learner 3.0.2 fails under the container's pandas 3.0.1 (KeyError on Series x[0]; float coordinates after
#     concat with empty frames), so every TIR step fails. pandas 2.2.3 (+ pytz) goes first on PYTHONPATH:
#       pip install --target "$PANDAS2" --no-deps --only-binary=:all: --python-version 3.12 \
#         --platform manylinux2014_x86_64 pandas==2.2.3 pytz
#   - the container gets a clean environment (--cleanenv): a shell function exported by the host shell (`which` on
#     some clusters) breaks the container's BusyBox `which`, LTR_retriever then finds no cd-hit-est and EDTA reports
#     0 bp of LTR elements.
# Input: the chromosomes of the calls (results/pericen/<sp>/input/<sp>.fa.fai, code/calls/prep.py) from
# scratch/<sp>/genome.fa, renamed c1..cN for EDTA (short plain names) and restored in the outputs.
# Options: --step all --sensitive 0 --anno 1 --evaluate 0; --species Rice for the two Oryza (with the curated
# rice7.0.0.liban for O. sativa), Maize with maizeTE02052020 for Z. mays, others otherwise.
# Output: data/te_annotations/<sp>.EDTA.{TEanno.gff3.gz,TEanno.sum,TElib.fa.gz}; then code/calls/te_gff.py SP makes
# the mapper's TE input.
#   usage: SIF=edta_2.3.0.sif PANDAS2=/path/to/pandas2 bash code/annotation/edta.sh SP [THREADS]
#          (needs apptainer or singularity, and samtools, on PATH)
set -euo pipefail
SP=$1; THREADS=${2:-16}
: "${SIF:?set SIF to the EDTA 2.3.0 image}"; : "${PANDAS2:?set PANDAS2 to the pandas 2.2.3 folder}"
RUN=$(command -v apptainer || command -v singularity)
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
case $SP in
  osativa)        SPECIES=Rice;   LIB=rice7.0.0.liban ;;
  oaustraliensis) SPECIES=Rice;   LIB= ;;
  zmays_t2t)      SPECIES=Maize;  LIB=maizeTE02052020 ;;
  *)              SPECIES=others; LIB= ;;
esac
WORK=$ROOT/scratch/$SP/edta; mkdir -p "$WORK/tmp"
cut -f1 "results/pericen/$SP/input/$SP.fa.fai" > "$WORK/chromosomes.txt"
awk '{print "c" NR "\t" $1}' "$WORK/chromosomes.txt" > "$WORK/names.tsv"
samtools faidx -n 60 "scratch/$SP/genome.fa" -r "$WORK/chromosomes.txt" \
  | awk 'NR == FNR {short[$2] = $1; next} /^>/ {print ">" short[substr($1, 2)]; next} 1' "$WORK/names.tsv" - \
  > "$WORK/genome.fa"
ARGS=(--genome genome.fa --species "$SPECIES" --step all --sensitive 0 --anno 1 --evaluate 0 --overwrite 0
      --threads "$THREADS")
[ -n "$LIB" ] && ARGS+=(--curatedlib "/usr/local/share/EDTA/database/$LIB")
cd "$WORK"
"$RUN" exec --cleanenv --env "TMPDIR=$WORK/tmp,LC_ALL=C.UTF-8,LANG=C.UTF-8,PYTHONPATH=/opt/pandas2" \
  --bind "$WORK" --bind "$PANDAS2:/opt/pandas2" "$SIF" EDTA.pl "${ARGS[@]}" > edta.log 2>&1

P=genome.fa.mod.EDTA; O=$ROOT/data/te_annotations/$SP.EDTA
mkdir -p "$ROOT/data/te_annotations"
awk 'NR == FNR {name[$1] = $2; next}
     /^##sequence-region/ {if ($2 in name) $2 = name[$2]; print; next}
     /^#/ {print; next}
     {split($0, f, "\t"); if (f[1] in name) sub(/^[^\t]+/, name[f[1]]); print}' names.tsv "$P.TEanno.gff3" \
  | gzip -9n > "$O.TEanno.gff3.gz"
cp "$P.TEanno.sum" "$O.TEanno.sum"
gzip -9nc "$P.TElib.fa" > "$O.TElib.fa.gz"
echo "[$SP] EDTA done -> data/te_annotations/$SP.EDTA.*"
