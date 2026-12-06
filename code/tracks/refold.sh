#!/usr/bin/env bash
# Re-fold a species' meta-profile, including any epigenetic tracks present in
# scratch/<sp>/ (H3K9me2.bed, H3K27me3.bed, siRNA.bed). Reuses cached genomic
# track beds + centromere coordinates; rewrites data/profiles/<sp>.tsv.
# Epigenetic marks folded if present: mCG, mCHG, mCHH, H3K9me2, H3K27me3, H3K4me3, siRNA, CENH3.
#   refold.sh <sp>
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=python3
SP="${1:?sp}"; DIR="$ROOT/scratch/$SP"

tracks="gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed"
for m in mCG mCHG mCHH H3K9me2 H3K27me3 H3K4me3 siRNA CENH3; do
  [ -s "$DIR/$m.bed" ] && tracks="$tracks,$m:$m.bed"
done
echo "[$SP] folding tracks: $tracks"
"$PY" "$ROOT/code/tracks/metaprofile.py" --dir "$DIR" --sizes "$DIR/chrom.sizes" \
  --cen "$ROOT/data/centromeres/$SP.tsv" --species "$SP" --nbins 100 \
  --tracks "$tracks" --out "$ROOT/data/profiles/$SP.tsv"
echo "[$SP] wrote data/profiles/$SP.tsv"
