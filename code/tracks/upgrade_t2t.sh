#!/usr/bin/env bash
# Build tracks for a species on a recent T2T assembly whose satellite arrays are
# resolved (unlike the older annotated assemblies). Per species:
#   1. extract T2T chromosomes (clean headers -> chromosome labels)
#   2. windowmasker soft-mask (-> transposon/repeat track)
#   3. liftoff gene models from the old annotated assembly (-> gene track)
#   4. FasTAN tandem repeats; auto-detect the centromeric-satellite period band
#   5. compute_tracks.sh  (satellite track + CEN from the satellite array)
#
# Expects in scratch/<sp>/ :  t2t/<ACC>.zip , ref_genome.fa.gz , genes.gff3.gz (old)
#   upgrade_t2t.sh <sp> <ACC> <window>
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=python3
FASTAN=FasTAN; TANBED=tanbed
SP="${1:?sp}"; ACC="${2:?accession}"; W="${3:-100000}"
DIR="$ROOT/scratch/$SP"; cd "$DIR"

# 1. extract + clean headers (keep chromosome-level sequences only) -----------
if [ ! -s genome.fa ]; then
  unzip -o -q "t2t/$ACC.zip" -d t2t/ex
  fna=$(find t2t/ex -name '*_genomic.fna' | head -1)
  # keep only true chromosome MOLECULES: "chromosome N," with a comma right after
  # the label (an unplaced scaffold may read "...chromosome 9 Oaus_scaffold_01," and
  # must NOT be renamed to "9", which would duplicate the real chromosome 9).
  awk '/^>/{ if(match($0,/chromosome ([A-Za-z0-9]+),/,m)){h=">"m[1];keep=1}else keep=0; if(keep)print h; next} keep' "$fna" > genome.fa
fi
samtools faidx genome.fa
echo "[$SP] T2T chroms: $(cut -f1 genome.fa.fai | tr '\n' ' ')"

# 2. windowmasker soft-mask -> genome.fa becomes the soft-masked sequence ------
if [ ! -s genome_sm.fa ]; then
  windowmasker -mk_counts -in genome.fa -out wm.counts 2>/dev/null
  windowmasker -ustat wm.counts -in genome.fa -outfmt fasta -out genome_sm.fa 2>/dev/null
fi
mv -f genome.fa genome_hardcoords.fa; mv -f genome_sm.fa genome.fa; samtools faidx genome.fa

# 3. liftoff genes from the old annotated assembly ----------------------------
if [ ! -s genes_t2t.gff3 ]; then
  gunzip -kf ref_genome.fa.gz; zcat genes.gff3.gz > ref_genes.gff3
  liftoff -p 8 -g ref_genes.gff3 -o genes_t2t.gff3 -dir liftoff_tmp genome.fa ref_genome.fa 2>liftoff.log || true
fi
gzip -c genes_t2t.gff3 > genes.gff3.gz
rm -f genes.bed   # force recompute from new gff

# 4. FasTAN + auto-detect the centromeric-satellite period band ---------------
if [ ! -s tan_arrays.bed ]; then
  "$FASTAN" -T8 genome.fa tan 2>fastan.log
  "$TANBED" tan.1aln 2>/dev/null \
    | awk -F'\t' 'BEGIN{OFS="\t"}{split($1,a," "); print a[1],$2,$3,$4,$5}' > tan_arrays.bed
fi
# dominant period among large (>5 kb) arrays, RESTRICTED to centromeric-satellite
# monomer sizes (~90-200 bp: CEN180 178, CEN178, CentO 155, CentC 156, CentBr 176,
# pBV 160). Without this cap the sum is dominated by the 8 kb 45S rDNA tandem repeat,
# which is NOT centromeric (it mis-called rice CEN before this fix).
read P BP < <(awk '$3-$2>5000 && $4>=90 && $4<=200{bp[$4]+=$3-$2} END{m=0;for(p in bp)if(bp[p]>m){m=bp[p];mp=p}; print mp, m}' tan_arrays.bed)
P=${P:-0}; BP=${BP:-0}
LO=$(( P*90/100 )); HI=$(( P*110/100 ))
echo "[$SP] dominant satellite period=${P}bp (band ${LO}-${HI}), array bp=${BP}"

# 5. compute tracks -----------------------------------------------------------
if [ "${BP}" -gt 1000000 ]; then        # real satellite array present
  export CEN_MODE=auto CENSAT_PMIN=$LO CENSAT_PMAX=$HI
else                                    # no centromeric satellite -> heterochromatin CEN
  export CEN_MODE=hetero
fi
export SP DIR TE_MODE=softmask W GENE_FEAT=gene
bash "$ROOT/code/tracks/compute_tracks.sh"
echo "[$SP] upgraded -> data/profiles/$SP.tsv"
