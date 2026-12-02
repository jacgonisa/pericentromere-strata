#!/usr/bin/env bash
# Tables from the mapper outputs in results/pericen/ (runs in seconds; no mapper needed):
#   data/pericentromere_calls.tsv, data/pericentromere_summary.tsv          collect.py
#   data/pericentromere_species_metrics.tsv, data/pericentromere_fold.tsv  metrics.py
#   data/pericentromere_ltr_proxy_check.tsv, data/rosa_pericentromere_by_class.tsv  checks.py
#   data/luzula_array_metrics.tsv                                           luzula_array_metrics.py
#   tables/Table_S1.tsv                                                     table_s1.py
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
P=scripts/pericentromeres
for s in collect metrics checks luzula_array_metrics table_s1; do
  python3 -W ignore $P/$s.py > /dev/null && echo "  $s.py ok"
done
