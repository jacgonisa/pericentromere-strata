#!/usr/bin/env bash
# Prep + run Piotr's pericentromere mapper for one species, parameters from
# config/pericen_species.tsv. All species in parallel:
#   tail -n +2 config/pericen_species.tsv | cut -f1 | xargs -P 6 -I{} bash scripts/pericentromeres/run_species.sh {}
set -euo pipefail
SP="${1:?sp}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
IFS=$'\t' read -r _ TE CENSAT MODE _ EXTRA < <(awk -F'\t' -v s="$SP" '$1==s' config/pericen_species.tsv)
[ -n "${MODE:-}" ] || { echo "[$SP] not in config/pericen_species.tsv"; exit 1; }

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
python3 scripts/pericentromeres/prep.py "$SP" "${prep[@]}" > "results/pericen/$SP/prep.log" 2>&1 \
  || { echo "[$SP] prep FAILED"; cat "results/pericen/$SP/prep.log"; exit 1; }

case "$MODE" in
  sat)    bash scripts/pericentromeres/run_mapper.sh "$SP" --censat "${names[@]}" ;;
  holo)   bash scripts/pericentromeres/run_mapper.sh "$SP" --censat "${names[@]}" --holocentric ;;
  te)     bash scripts/pericentromeres/run_mapper.sh "$SP" ;;
  sat+te) bash scripts/pericentromeres/run_mapper.sh "$SP" --censat "${names[@]}"
          TAG=_te bash scripts/pericentromeres/run_mapper.sh "$SP" ;;
esac
