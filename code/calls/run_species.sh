#!/usr/bin/env bash
# Prep + run Piotr's pericentromere mapper for one species, parameters from
# code/calls/species.tsv. All species in parallel:
#   tail -n +2 code/calls/species.tsv | cut -f1 | xargs -P 6 -I{} bash code/calls/run_species.sh {}
set -euo pipefail
SP="${1:?sp}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
IFS=$'\t' read -r _ TE CENSAT MODE _ EXTRA < <(awk -F'\t' -v s="$SP" '$1==s' code/calls/species.tsv)
[ -n "${MODE:-}" ] || { echo "[$SP] not in code/calls/species.tsv"; exit 1; }

prep=(--te "${TE%%|*}")
[ -n "${EXTRA:-}" ] && prep+=($EXTRA)    # optional 6th column: extra pericen_prep.py args
[[ "$TE" == *"|"* ]] && prep+=(--ltr-attr "${TE#*|}")
names=()
if [ "$CENSAT" != "-" ]; then
  IFS=',' read -ra bands <<< "$CENSAT"; prep+=(--censat "${bands[@]}")
  names=($(printf '%s\n' "${bands[@]}" | cut -d: -f1 | sort -u))
  [ "$MODE" = "holo" ] && prep+=(--censat-minlen 1000)   # holocentric Lusy arrays are small
  prep+=(--split-censat 1000)   # TRASH-like rows: the mapper drops satellite clusters with <2 interior rows
fi
mkdir -p "results/pericen/$SP"
python3 code/calls/prep.py "$SP" "${prep[@]}" > "results/pericen/$SP/prep.log" 2>&1 \
  || { echo "[$SP] prep FAILED"; cat "results/pericen/$SP/prep.log"; exit 1; }

case "$MODE" in
  sat)    bash code/calls/run_mapper.sh "$SP" --censat "${names[@]}" ;;
  holo)   bash code/calls/run_mapper.sh "$SP" --censat "${names[@]}" --holocentric ;;
  te)     bash code/calls/run_mapper.sh "$SP" ;;
  sat+te) bash code/calls/run_mapper.sh "$SP" --censat "${names[@]}"
          TAG=_te bash code/calls/run_mapper.sh "$SP" ;;
esac
