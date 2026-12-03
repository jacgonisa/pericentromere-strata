#!/usr/bin/env bash
# Pericentromere calls end to end: mapper inputs -> calls for all 19 genomes -> tables.
# Needs the pericentromere mapper in $MAPPER_DIR (README.md in this folder) and the per-genome inputs
# in scratch/<sp>/ written by code/tracks/. Mapper outputs go to results/pericen/ (not committed).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
P=code/calls
MAPPER_DIR="${MAPPER_DIR:-$ROOT/external/pericentromere_mapper}"; export MAPPER_DIR

# 0a. TE inputs from classified annotations (the genomes whose --te in species.tsv is scratch/<sp>/te_edta.gff3.gz)
python3 $P/te_gff.py $(awk -F'\t' '$2 ~ /te_edta\.gff3\.gz$/ {print $1}' $P/species.tsv)

# 0b. no-plot copies of the mapper (per-chromosome PDF loops skipped: same calls, ~10x faster), and a
#    copy that also writes the per-window scores (Fig. 1d)
for s in 55_map_centromeric_regions_v2 55_map_centromeric_regions_cli; do
  [ -f "$MAPPER_DIR/$s.R" ] || { echo "mapper not found in $MAPPER_DIR"; exit 1; }
  sed 's/for(j in which\.chromosomes\.in\.table) {/for(j in integer(0)) { # NOPLOT/' "$MAPPER_DIR/$s.R" > "$MAPPER_DIR/${s}_noplot.R"
done
DUMP='write.csv(do.call(rbind, lapply(seq_along(window_scores), function(j) if(!is.null(window_scores[[j]])) cbind(chromosome = genome_metadata$chromosome.name[j], window_scores[[j]]))), file = paste0(out_dir, "/", fasta_name, "_window_scores.csv"), row.names = FALSE) # DUMP (local copy only)'
awk -v dump="$DUMP" '{ print } /window_scores <- compute_window_scores\(mask_cen = (TRUE|FALSE)\)/ { print "    " dump }' \
  "$MAPPER_DIR/55_map_centromeric_regions_v2_noplot.R" > "$MAPPER_DIR/55_map_centromeric_regions_v2_noplot_dump.R"

# 1. all genomes, parameters from code/calls/species.tsv
tail -n +2 $P/species.tsv | cut -f1 | xargs -P 6 -I{} bash $P/run_species.sh {}

# 2. Fig. 1d: A. thaliana v2 again, writing the per-window scores
DUMP=1 bash $P/run_mapper.sh athaliana --censat CEN178
cp results/pericen/athaliana/v2_dump/athaliana.fa_window_scores.csv data/supporting/athaliana_window_scores.csv

# 3. Methods S1 check: A. thaliana with every classified TE counted as an LTR
O=results/pericen/athaliana_allTE_as_LTR; mkdir -p $O/v2
python3 $P/prep.py athaliana --te gff:scratch/athaliana/te.gff3.gz --ltr-attr '.' --censat CEN178:170-186 \
  --split-censat 1000 --out $O/input > $O/prep.log 2>&1
Rscript "$MAPPER_DIR/55_map_centromeric_regions_v2_noplot.R" --te $O/input/te.gff3 --genes $O/input/genes.gff3 \
  --repeats $O/input/repeats.csv --fai $O/input/athaliana.fa.fai --censat CEN178 --out $O/v2 > $O/v2/run.log 2>&1

# 4. tables: calls and checks from results/pericen/, then the rest
python3 -W ignore $P/collect.py > /dev/null && python3 -W ignore $P/checks.py > /dev/null
bash $P/tables.sh
