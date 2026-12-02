#!/usr/bin/env bash
# Normalize tomato CENH3 ChIP-seq by Heinz-1706 input: log2((CENH3+1)/(input+1)) CPM per window,
# floored at 0 -> scratch/slycopersicum/CENH3_norm.bed, folded and swapped into data/profiles/slycopersicum.tsv.
# CENH3: SRR32058434; input: SRR32058433 (PRJNA1201608).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SP=slycopersicum
DIR="$ROOT/scratch/$SP"
THREADS="${THREADS:-16}"
PY=python3

cd "$ROOT"
[ -s "$DIR/genome.fa" ] || bash code/tracks/run_species.sh "$SP" --keep-fasta
[ -s "$DIR/CENH3.bed" ] || THREADS="$THREADS" bash code/tracks/epi_track.sh "$SP" CENH3 chip SRR32058434
THREADS="$THREADS" bash code/tracks/epi_track.sh "$SP" INPUT chip SRR32058433

python - <<'PY'
from pathlib import Path
import math
chip = Path('scratch/slycopersicum/CENH3.bed').read_text().splitlines()
ctrl = Path('scratch/slycopersicum/INPUT.bed').read_text().splitlines()
out = []
for a, b in zip(chip, ctrl):
    fa = a.split('\t'); fb = b.split('\t')
    assert fa[:3] == fb[:3]
    c = float(fa[3]); i = float(fb[3])
    # CPM ratio with a small pseudocount; floor at zero for plotting.
    v = max(math.log2((c + 1.0) / (i + 1.0)), 0.0)
    out.append('\t'.join(fa[:3] + [f'{v:.6g}']))
Path('scratch/slycopersicum/CENH3_norm.bed').write_text('\n'.join(out) + '\n')
PY

python code/tracks/metaprofile.py \
  --dir "$DIR" \
  --sizes "$DIR/chrom.sizes" \
  --cen "data/centromeres/$SP.tsv" \
  --species "$SP" \
  --nbins 100 \
  --tracks CENH3:CENH3_norm.bed \
  --out "$DIR/CENH3_norm.profile.tsv"
awk 'BEGIN{FS=OFS="\t"} NR==1 || $4!="CENH3"' "data/profiles/$SP.tsv" > "$DIR/$SP.no_cenh3.tsv"
tail -n +2 "$DIR/CENH3_norm.profile.tsv" >> "$DIR/$SP.no_cenh3.tsv"
mv "$DIR/$SP.no_cenh3.tsv" "data/profiles/$SP.tsv"

