#!/usr/bin/env bash
# Replace Chlamydomonas TE density with the real Phytozome v6.1 repeat GFF.
# Requires the authenticated JGI download:
#   raw/creinhardtii/CreinhardtiiCC_4532_707_v6.1.repeatmasked_assembly_v6.0.gff3.gz
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SP=creinhardtii
DIR="$ROOT/scratch/$SP"
GFF="$ROOT/raw/creinhardtii/CreinhardtiiCC_4532_707_v6.1.repeatmasked_assembly_v6.0.gff3.gz"
BEDTOOLS="${BEDTOOLS:-bedtools}"

[ -s "$GFF" ] || { echo "Missing $GFF" >&2; exit 1; }
[ -s "$DIR/windows.bed" ] || { echo "Missing $DIR/windows.bed" >&2; exit 1; }
command -v "$BEDTOOLS" >/dev/null || { echo "Missing executable bedtools ($BEDTOOLS)" >&2; exit 1; }

cd "$DIR"
gzip -t "$GFF"

zcat "$GFF" \
  | awk -F'\t' 'BEGIN{OFS="\t"} NF>=9 && $1 ~ /^chromosome_[0-9]+$/ && $9 ~ /(^|;)class=/ && $3 !~ /target_site_duplication|long_terminal_repeat/ {print $1,$4-1,$5}' \
  | sort -k1,1 -k2,2n \
  | "$BEDTOOLS" merge -i - > te.phytozome_repeatmasked.bed

"$BEDTOOLS" coverage -a windows.bed -b te.phytozome_repeatmasked.bed   | awk 'BEGIN{OFS="	"}{print $1,$2,$3,$7}'   | sort -k1,1 -k2,2n > tecov.bed

cp tecov.bed tecov.phytozome_repeatmasked.bed
bash "$ROOT/scripts/tracks/refold.sh" "$SP"

echo "[$SP] TE track rebuilt from Phytozome repeatmasked GFF and refolded"
