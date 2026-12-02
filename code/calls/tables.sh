#!/usr/bin/env bash
# Tables from the committed calls (seconds, no mapper needed):
#   data/pericentromere_species_metrics.tsv, data/supporting/pericentromere_fold.tsv   metrics.py
#   data/supporting/luzula_array_metrics.tsv                                            luzula_array_metrics.py
#   data/Table_S1.tsv                                                                   table_s1.py
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
for s in metrics luzula_array_metrics table_s1; do
  python3 -W ignore code/calls/$s.py > /dev/null && echo "  $s.py ok"
done
