#!/usr/bin/env bash
# Helixer 0.3.6 gene models for one genome, as made for this study (CSD3, NVIDIA A100, December 2026), and the gene
# spans the calls read. Model: land_plant (land_plant_v0.3_a_0080.h5), defaults otherwise, also for the two green
# algae (the closest model available). Input: the chromosomes of scratch/<sp>/windows.bed (the set the calls and
# profiles use), cut from scratch/<sp>/genome.fa with their own names. A genome over 2.2 Gb (wheat) runs in bins of
# whole chromosomes of at most 2.2 Gb; Helixer predicts each sequence on its own, so the bins only bound memory and
# time, and their GFF3s are concatenated.
#   -> scratch/<sp>/<sp>.helixer.gff3.gz (the full models; on Zenodo with the paper)
#   -> data/gene_spans/<sp>.helixer.bed.gz: gene rows as chromosome, start (0-based), end, ID, ., strand; the --genes
#      input of code/calls/prep.py (code/calls/species.tsv) and of code/tracks/gene_track.sh
# Luzula sylvatica was not run here: its Helixer models (same command) come with the DToL centromere atlas
# (doi:10.5281/zenodo.24087910, GCA_946800325.1), chromosomes OX326956.1-OX326961.1 renamed chr1-chr6 (equal lengths).
#   usage: SIF=<Helixer 0.3.6 container> MODELS=<folder holding land_plant/> bash code/annotation/helixer.sh SP
#          (a GPU, singularity or apptainer, samtools)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd); cd "$ROOT"
SP=$1; D=scratch/$SP; : "${SIF:?path of the Helixer 0.3.6 container}"; : "${MODELS:?model folder}"
MAXBIN=2200000000
[ -f "$D/genome.fa.fai" ] || samtools faidx "$D/genome.fa"
# bins of whole chromosomes, in windows.bed order
cut -f1 "$D/windows.bed" | awk '!seen[$0]++' \
  | awk -v M=$MAXBIN 'NR == FNR {len[$1] = $2; next}
      {if (b == 0 || sum + len[$1] > M) {b++; sum = 0}; sum += len[$1]; print $1 "\t" b}' "$D/genome.fa.fai" - \
  > "$D/helixer_bins.tsv"
body=$D/$SP.helixer.gff3.body; : > "$body"
for b in $(cut -f2 "$D/helixer_bins.tsv" | sort -nu); do
  T=$(mktemp -d)
  samtools faidx "$D/genome.fa" $(awk -v b="$b" '$2 == b {print $1}' "$D/helixer_bins.tsv") > "$T/bin.fa"
  singularity exec --nv -B "$MODELS" -B "$T" "$SIF" \
    Helixer.py --lineage land_plant --fasta-path "$T/bin.fa" --species "${SP}_bin$b" \
      --gff-output-path "$T/bin.gff3" --downloaded-model-path "$MODELS"
  grep -v '^##gff-version' "$T/bin.gff3" >> "$body"
  rm -rf "$T"
done
{ echo "##gff-version 3"; cat "$body"; } | gzip > "$D/$SP.helixer.gff3.gz"; rm -f "$body"
zcat "$D/$SP.helixer.gff3.gz" \
  | awk -F'\t' -v OFS='\t' '$3 == "gene" {id = $9; sub(/.*ID=/, "", id); sub(/;.*/, "", id); print $1, $4 - 1, $5, id, ".", $7}' \
  | sort -k1,1 -k2,2n | gzip -9n > "data/gene_spans/$SP.helixer.bed.gz"
echo "[$SP] $(zcat "data/gene_spans/$SP.helixer.bed.gz" | wc -l) Helixer genes -> data/gene_spans/$SP.helixer.bed.gz"
