#!/usr/bin/env bash
# Add maize H3K9me2 ChIP-seq to the B73 NAM v5/Mo17 T2T maize panel.
# Long-running: builds bowtie2 index in scratch/zmays_t2t if absent, aligns
# root-tip H3K9me2 ChIP-seq reads (epi_track.sh -> scratch/zmays_t2t/H3K9me2.bed) and
# refolds all maize tracks into data/profiles/zmays.tsv.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=python3
THREADS="${THREADS:-24}"
export THREADS

cd "$ROOT"
mkdir -p logs

# Published B73 root-tip H3K9me2 ChIP-seq, 2C nuclei, PRJNA476661.
bash code/tracks/epi_track.sh zmays_t2t H3K9me2 chip SRR7360442,SRR7360440

# Fold into the canonical maize species id used by the gallery.
"$PY" code/tracks/metaprofile.py \
  --dir scratch/zmays_t2t \
  --sizes scratch/zmays_t2t/chrom.sizes \
  --cen data/centromeres/zmays.tsv \
  --species zmays \
  --nbins 100 \
  --tracks gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed,H3K9me2:H3K9me2.bed \
  --out data/profiles/zmays.tsv

