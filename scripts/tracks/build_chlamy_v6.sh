#!/usr/bin/env bash
# Build Chlamydomonas reinhardtii tracks on the CC-4532 v6.1 reference
# (Craig et al. 2023; Phytozome) -- the only assembly with the centromeres
# (ZeppL-LINE1 clusters) actually resolved. v5.5 has several centromeres in gaps,
# so CenH3 reads at those loci are lost; v6.1 fixes this.
#
# Inputs (Phytozome login-only -> download manually into raw/creinhardtii/, or set DL=<dir>):
#   $DL/CreinhardtiiCC_4532_707_v6.0.fa          unmasked assembly
#   $DL/CreinhardtiiCC_4532_707_v6.1.gene.gff3   gene annotation
# We windowmasker-softmask ourselves (no repeat GFF supplied) -> TE track.
#
# Epigenetics aligned to v6.1:
#   CENH3   CUT&Tag  PRJNA1060758  (the single C. reinhardtii CenH3 dataset)
#   H3K4me3 ChIP     dedicated vegetative Cr_H3K4me3 reps (euchromatin contrast)
# Centromere = CenH3 peak (the definition); the genomic tracks (gene/TE/GC) are
# then flat around it -> the "naked" signature.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=python3
DL="${DL:-$ROOT/raw/creinhardtii}"   # Phytozome v6.1 FASTA + gene GFF3, placed here by hand
SP=creinhardtii; DIR="$ROOT/scratch/$SP"; W=20000
mkdir -p "$DIR"; cd "$DIR"

# 1. nuclear chromosomes only (chromosome_01..17), windowmasker soft-mask -------
if [ ! -s genome.fa ]; then
  seqkit grep -r -p '^chromosome_[0-9]+$' "$DL/CreinhardtiiCC_4532_707_v6.0.fa" > genome_raw.fa
  windowmasker -mk_counts -in genome_raw.fa -out wm.counts 2>/dev/null
  windowmasker -ustat wm.counts -in genome_raw.fa -outfmt fasta -out genome.fa 2>/dev/null
  rm -f genome_raw.fa
fi
samtools faidx genome.fa
echo "[$SP] v6.1 chroms: $(cut -f1 genome.fa.fai | tr '\n' ' ')"
cp "$DL/CreinhardtiiCC_4532_707_v6.1.gene.gff3" genes_v6.gff3
gzip -c genes_v6.gff3 > genes.gff3.gz
rm -f genes.bed   # force recompute from v6 gff

# 2. genomic tracks (naked: no satellite; CEN provisionally from heterochromatin,
#    re-called from CenH3 below) -----------------------------------------------
export SP DIR TE_MODE=softmask W GENE_FEAT=gene CEN_MODE=hetero
bash "$ROOT/scripts/tracks/compute_tracks.sh"

# 3. epigenetics aligned to v6.1 ----------------------------------------------
bash "$ROOT/scripts/tracks/epi_track.sh" "$SP" CENH3   chip "SRR27422947,SRR27422946,SRR27422943"
bash "$ROOT/scripts/tracks/epi_track.sh" "$SP" H3K4me3 chip "SRR28927282,SRR28927281"

# 4. centromere = CenH3 peak, then fold everything ----------------------------
"$PY" "$ROOT/scripts/tracks/call_cen.py" --signal CENH3.bed --frac 0.5 --smooth 3 \
  > "$ROOT/config/centromeres/$SP.tsv"
echo "[$SP] CEN from CenH3:"; cat "$ROOT/config/centromeres/$SP.tsv"
bash "$ROOT/scripts/tracks/refold.sh" "$SP"
echo "[$SP] done -> tracks/$SP.tsv (v6.1 + CENH3 + H3K4me3)"
