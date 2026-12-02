#!/usr/bin/env bash
# Run the pericentromere mapper of P. Włodzimierz (version 2 = primary, version 1 = check) on the
# inputs written by prep.py, into results/pericen/<sp>/{v2,v1}/.
# The mapper is not part of this repository: see external/README.md. Before the first run, make the
# no-plot copies used for the paper with scripts/pericentromeres/local_mapper_copies.sh.
#
# Usage: run_mapper.sh <sp> [mapper args, e.g. --censat CEN178 | --censat Lusy1 Lusy2 --holocentric]
#   TAG=_te  run_mapper.sh <sp>      second mode into results/pericen/<sp>/{v2,v1}_te (Rosa canina)
#   DUMP=1   run_mapper.sh <sp> ...  v2 only, also writing per-window scores into
#                                    results/pericen/<sp>/v2_dump (Fig. 1d uses athaliana)
set -euo pipefail
SP="${1:?usage: run_mapper.sh <sp> [mapper args]}"; shift
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
CODE="${MAPPER_DIR:-$ROOT/external/pericentromere_mapper}"
IN="$ROOT/results/pericen/$SP/input"
declare -A SCRIPT=([v2]=55_map_centromeric_regions_v2_noplot.R [v1]=55_map_centromeric_regions_cli_noplot.R)
VERSIONS=(v2 v1)
if [ -n "${DUMP:-}" ]; then SCRIPT[v2]=55_map_centromeric_regions_v2_noplot_dump.R; VERSIONS=(v2); fi
for v in "${VERSIONS[@]}"; do
  [ -f "$CODE/${SCRIPT[$v]}" ] || { echo "not found: $CODE/${SCRIPT[$v]} (run local_mapper_copies.sh; see external/README.md)"; exit 1; }
  OUT="$ROOT/results/pericen/$SP/$v${TAG:-}${DUMP:+_dump}"; mkdir -p "$OUT"
  Rscript "$CODE/${SCRIPT[$v]}" --te "$IN/te.gff3" --genes "$IN/genes.gff3" \
    --repeats "$IN/repeats.csv" --fai "$IN/$SP.fa.fai" "$@" --out "$OUT" > "$OUT/run.log" 2>&1 \
    && echo "[$SP $v] ok" || { echo "[$SP $v] FAILED - see $OUT/run.log"; tail -5 "$OUT/run.log"; }
done
