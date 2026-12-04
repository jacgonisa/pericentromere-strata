#!/usr/bin/env bash
# Build the wheat panel on CS-IAAS v1.1, the 2025 T2T Chinese Spring assembly.
#
# Source: Liu et al. Nat Genet 2025, doi:10.1038/s41588-025-02137-x.
# Assembly/annotation: Zenodo 10.5281/zenodo.10716954; GenBank GCA_040256815.2.
# Centromeres: Nature Genetics Supplementary Table 18 CENH3-defined CS-IAAS intervals.
# TE track: Zenodo TE_v1.1.gff3 from the paper, not windowmasker.
#
# This is intentionally not wired into run_species.sh: wheat is 14.5 Gb and this
# build is a large, explicit upgrade job.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export PY=python3
FASTAN="${FASTAN:-FasTAN}"
TANBED="${TANBED:-tanbed}"

SP=taestivum
W="${W:-1000000}"
DIR="$ROOT/scratch/$SP"
mkdir -p "$DIR/cs_iaas"
cd "$DIR"

ASM_ZIP="cs_iaas/CS-IAAS_v1.1.zip"
ANN_ZIP="cs_iaas/CS-IAAS_v1.1_annotation.zip"
TE_GFF="cs_iaas/TE_v1.1.gff3"
SUPP_XLSX="cs_iaas/41588_2025_2137_MOESM4_ESM.xlsx"

if [ ! -s "$ASM_ZIP" ]; then
  curl -L "https://zenodo.org/api/records/10716954/files/CS-IAAS_v1.1.zip/content" -o "$ASM_ZIP"
fi
if [ ! -s "$ANN_ZIP" ]; then
  curl -L "https://zenodo.org/api/records/10716954/files/CS-IAAS_v1.1_annotation.zip/content" -o "$ANN_ZIP"
fi
if [ ! -s "$TE_GFF" ]; then
  curl -L "https://zenodo.org/api/records/10716954/files/TE_v1.1.gff3/content" -o "$TE_GFF"
fi
if [ ! -s "$SUPP_XLSX" ]; then
  curl -L "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-025-02137-x/MediaObjects/41588_2025_2137_MOESM4_ESM.xlsx" -o "$SUPP_XLSX"
fi

if [ ! -s cs_iaas/genome.raw.fa ]; then
  unzip -o -q "$ASM_ZIP" -d cs_iaas/assembly
  asm_fa=$(find cs_iaas/assembly -type f \( -name '*.fa' -o -name '*.fasta' -o -name '*.fna' -o -name '*.fa.gz' -o -name '*.fasta.gz' -o -name '*.fna.gz' \) | head -1)
  [ -n "$asm_fa" ] || { echo "No FASTA found in $ASM_ZIP"; exit 1; }
  zcat -f "$asm_fa" > cs_iaas/genome.raw.fa
fi

if [ ! -s genome_hardcoords.fa ]; then
  awk '
    /^>/ {
      id = ""
      if (match($0, /^>([1-7][ABD])([[:space:]]|$)/, m)) id = m[1]
      else if (match($0, /^>Chr([1-7][ABD])([[:space:]]|$)/, m)) id = m[1]
      else if (match($0, /chromosome[ _:-]*([1-7][ABD])([,[:space:]]|$)/, m)) id = m[1]
      else if (match($0, /(Chr)?([1-7][ABD])/, m)) id = m[2]
      keep = (id != "")
      if (keep) print ">" id
      next
    }
    keep { print }
  ' cs_iaas/genome.raw.fa > genome_hardcoords.fa
fi

samtools faidx genome_hardcoords.fa
chrom_count=$(cut -f1 genome_hardcoords.fa.fai | wc -l)
[ "$chrom_count" -eq 21 ] || { echo "Expected 21 wheat chromosomes, found $chrom_count"; cut -f1 genome_hardcoords.fa.fai; exit 1; }

# Genes: the high-confidence set only (CS-IAAS_v1.1_HC.gff3). The archive also holds CS-IAAS_v1.1_LC.gff3
# (low-confidence models, mostly TE-related fragments); until 2026-12-04 a 'find | head -1' here picked the LC file,
# so the wheat gene track and calls used low-confidence genes only (bp Jaccard with HC 0.002).
if [ ! -s cs_iaas/genes_HC.raw.gff3 ]; then
  [ -s cs_iaas/annotation/CS-IAAS_v1.1_HC.gff3 ] || unzip -o -q "$ANN_ZIP" -d cs_iaas/annotation
  gff=cs_iaas/annotation/CS-IAAS_v1.1_HC.gff3
  [ -s "$gff" ] || { echo "No CS-IAAS_v1.1_HC.gff3 in $ANN_ZIP"; exit 1; }
  cp "$gff" cs_iaas/genes_HC.raw.gff3
fi

awk -F'\t' 'BEGIN{OFS="\t"}
  /^#/ { print; next }
  {
    id = ""
    if ($1 ~ /^[1-7][ABD]$/) id = $1
    else if (match($1, /^Chr([1-7][ABD])$/, m)) id = m[1]
    else if (match($1, /([1-7][ABD])/, m)) id = m[1]
    if (id != "") { $1 = id; print }
  }
' cs_iaas/genes_HC.raw.gff3 | gzip -c > genes.gff3.gz
rm -f genes.bed

cp -f genome_hardcoords.fa genome.fa
samtools faidx genome.fa
cut -f1,2 genome.fa.fai > chrom.sizes
bedtools makewindows -g chrom.sizes -w "$W" | sort -k1,1 -k2,2n > windows.bed

awk -F'\t' 'BEGIN{OFS="\t"}
  /^#/ { next }
  {
    id = ""
    if ($1 ~ /^[1-7][ABD]$/) id = $1
    else if (match($1, /^Chr([1-7][ABD])$/, m)) id = m[1]
    else if (match($1, /([1-7][ABD])/, m)) id = m[1]
    if (id != "") { $1 = id; print }
  }
' "$TE_GFF" | gzip -c > te.gff3.gz

"$PY" - "$SUPP_XLSX" "$ROOT/data/centromeres/$SP.tsv" <<'PY_SUPP'
import sys
from openpyxl import load_workbook
xlsx, out = sys.argv[1], sys.argv[2]
wb = load_workbook(xlsx, read_only=True, data_only=True)
ws = wb["Supplementary Table 18"]
rows = []
for row in ws.iter_rows(min_row=5, values_only=True):
    chrom, pos = row[0], row[3]
    if chrom is None or pos is None:
        continue
    chrom = str(chrom).strip().removeprefix("Chr")
    pos = str(pos).strip()
    if "-" not in pos:
        continue
    start_mb, end_mb = pos.split("-", 1)
    rows.append((chrom, round(float(start_mb) * 1_000_000), round(float(end_mb) * 1_000_000)))
with open(out, "w") as handle:
    handle.write("chrom\tcen_start\tcen_end\n")
    for chrom, start, end in rows:
        handle.write(f"{chrom}\t{start}\t{end}\n")
if len(rows) != 21:
    raise SystemExit(f"expected 21 centromeres from Supplementary Table 18, found {len(rows)}")
PY_SUPP
echo "[$SP] CEN from CS-IAAS Supplementary Table 18:"
cat "$ROOT/data/centromeres/$SP.tsv"

if [ ! -s cs_iaas/fastan.done ]; then
  rm -f tan_arrays.bed tan.1aln tan.*aln fastan.log
  "$FASTAN" -T"${FASTAN_THREADS:-16}" genome.fa tan 2>fastan.log
  "$TANBED" tan.1aln 2>/dev/null \
    | awk -F'\t' 'BEGIN{OFS="\t"}{split($1,a," "); print a[1],$2,$3,$4,$5}' > tan_arrays.bed
  touch cs_iaas/fastan.done
fi

tail -n +2 "$ROOT/data/centromeres/$SP.tsv" > cs_iaas/curated_centromeres.bed
read P BP < <(bedtools intersect -a tan_arrays.bed -b cs_iaas/curated_centromeres.bed -wa \
  | awk '$3>$2 && $4>=50 && $4<=1000 {bp[$4]+=$3-$2} END{m=0; mp=0; for(p in bp) if(bp[p]>m){m=bp[p]; mp=p}; print mp, m}')
P=${P:-0}; BP=${BP:-0}
if [ "$P" -gt 0 ]; then
  export CENSAT_PMIN=$(( P*90/100 ))
  export CENSAT_PMAX=$(( P*110/100 ))
  echo "[$SP] dominant curated-centromere-overlapping tandem period=${P}bp (${CENSAT_PMIN}-${CENSAT_PMAX}), bp=${BP}"
else
  export CENSAT_PMIN=50 CENSAT_PMAX=1000
  echo "[$SP] no dominant curated-centromere-overlapping tandem period; using broad 50-1000 bp satellite band"
fi

export SP DIR W TE_MODE=gff TE_GFF=te.gff3.gz CEN_MODE=curated GENE_FEAT=gene
bash "$ROOT/code/tracks/compute_tracks.sh"
bash "$ROOT/code/tracks/refold.sh" "$SP"

echo "[$SP] CS-IAAS T2T wheat build complete -> data/profiles/$SP.tsv"
