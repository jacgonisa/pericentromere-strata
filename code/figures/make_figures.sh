#!/usr/bin/env bash
# Figs 1-3 and S2 from the tables in data/ (about 1 min). Panels are drawn at final size into
# figures/figureN/panels/ and assembled at true size into figures/figureN/FigN.{pdf,png}
# (layouts in code/figures/layout/).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
F=code/figures
Rscript $F/canonical_profiles.R
for s in fig1 fig2 fig3a fig3b figS2; do Rscript $F/$s.R > /dev/null 2>&1 && echo "  $s.R ok" || { echo "  $s.R FAILED"; Rscript $F/$s.R; exit 1; }; done
for n in 1 2 3 S2; do python3 $F/assemble_figure.py $F/layout/Fig$n.json figures/figure$n/Fig$n; done
rm -f figures/figure?/Fig?.svg figures/figureS2/FigS2.svg
