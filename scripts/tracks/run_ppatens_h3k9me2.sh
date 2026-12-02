#!/usr/bin/env bash
# Physcomitrium patens H3K9me2 ChIP-seq (Widiez et al. 2014; SRR765949, SRR765958) aligned to
# Phypa V3 (scratch/ppatens/genome.fa) with epi_track.sh -> scratch/ppatens/H3K9me2.bed, then
# refold.sh rewrites tracks/ppatens.tsv. Restores the genome with run_species.sh if absent.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"

THREADS="${THREADS:-8}"
RUNS="${RUNS:-SRR765949,SRR765958}"

echo "[ppatens/H3K9me2] using Widiez et al. 2014 controls: $RUNS"

if [ ! -s scratch/ppatens/genome.fa ]; then
  echo "[ppatens/H3K9me2] rebuilding Phypa V3 genome FASTA"
  bash scripts/tracks/run_species.sh ppatens --keep-fasta
fi

echo "[ppatens/H3K9me2] mapping and binning H3K9me2"
THREADS="$THREADS" bash scripts/tracks/epi_track.sh ppatens H3K9me2 chip "$RUNS"

echo "[ppatens/H3K9me2] refolding track"
bash scripts/tracks/refold.sh ppatens

echo "[ppatens/H3K9me2] done"
