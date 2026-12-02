#!/usr/bin/env bash
# All figure panels and the assembled Figs 1-3 (about 1 min), from the tables in data/, tracks/ and results/.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
F=scripts/figures
Rscript $F/canonical_profiles.R
for s in fig1 fig2 fig3a fig3b; do Rscript $F/$s.R > /dev/null 2>&1 && echo "  $s.R ok" || { echo "  $s.R FAILED"; Rscript $F/$s.R; exit 1; }; done
for n in 1 2 3; do python3 $F/assemble_figure.py figures/Fig${n}_layout.json figures/Fig$n; done
