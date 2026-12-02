#!/usr/bin/env bash
# Rebuild every table and figure from the mapper outputs (results/pericen), tracks and data in this
# repository, then compare with the committed versions: tables byte for byte, figure text exactly
# (SVG) and figure images pixel for pixel (PNG; font or cairo differences between systems show up here).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; cd "$ROOT"
REF="$(mktemp -d)"; trap 'rm -rf "$REF"' EXIT
cp -r data tables figures "$REF"/
echo "tables:";  bash scripts/pericentromeres/tables.sh
echo "figures:"; bash scripts/figures/build_all.sh > /dev/null
python3 tests/compare.py "$REF"
