#!/usr/bin/env bash
# Pericentromere stage, end to end: mapper inputs -> calls for all 19 genomes -> tables.
# Needs the mapper (external/README.md) and the per-species inputs in scratch/<sp>/ written by the
# track stage (scripts/tracks/README.md). Runs 6 species in parallel; wheat and maize take longest.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
P=scripts/pericentromeres
MAPPER_DIR="${MAPPER_DIR:-$ROOT/external/pericentromere_mapper}"; export MAPPER_DIR
bash $P/local_mapper_copies.sh

# 1. all genomes, parameters from config/pericen_species.tsv
tail -n +2 config/pericen_species.tsv | cut -f1 | xargs -P 6 -I{} bash $P/run_species.sh {}

# 2. Fig. 1d: A. thaliana v2 again, writing the per-window scores
DUMP=1 bash $P/run_mapper.sh athaliana --censat CEN178

# 3. Methods S1 check: A. thaliana with every classified TE counted as an LTR
O=results/pericen/athaliana_allTE_as_LTR; mkdir -p $O/v2
python3 $P/prep.py athaliana --te gff:scratch/athaliana/te.gff3.gz --ltr-attr '.' --censat CEN178:170-186 \
  --split-censat 1000 --out $O/input > $O/prep.log 2>&1
Rscript "$MAPPER_DIR/55_map_centromeric_regions_v2_noplot.R" --te $O/input/te.gff3 --genes $O/input/genes.gff3 \
  --repeats $O/input/repeats.csv --fai $O/input/athaliana.fa.fai --censat CEN178 --out $O/v2 > $O/v2/run.log 2>&1

# 4. tables
bash $P/tables.sh
