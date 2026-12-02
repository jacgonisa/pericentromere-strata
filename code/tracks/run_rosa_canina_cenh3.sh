#!/usr/bin/env bash
# Map Rosa canina S27 CENH3 ChIP-seq from PRJNA1111045 / SRR32424402 and add it to the TEL->CEN panels.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=python3
SP=rcanina
RUN=SRR32424402
MARK=CENH3
THREADS="${THREADS:-8}"
DIR="$ROOT/scratch/$SP"

cd "$ROOT"
[ -s "$DIR/genome.fa" ] || { echo "[rcanina CENH3] need $DIR/genome.fa"; exit 1; }
[ -s "$DIR/windows.bed" ] || { echo "[rcanina CENH3] need $DIR/windows.bed"; exit 1; }
[ -s "$ROOT/data/centromeres/$SP.tsv" ] || { echo "[rcanina CENH3] need data/centromeres/$SP.tsv"; exit 1; }

THREADS="$THREADS" bash "$ROOT/code/tracks/epi_track.sh" "$SP" "$MARK" chip "$RUN"

"$PY" "$ROOT/code/tracks/metaprofile.py"   --dir "$DIR"   --sizes "$DIR/chromosomes.sizes"   --cen "$ROOT/data/centromeres/$SP.tsv"   --species "$SP"   --nbins 100   --tracks CENH3:CENH3.bed   --out "$DIR/CENH3.profile.tsv"

awk 'BEGIN{FS=OFS="	"} NR==1 || $4!="CENH3"' "$ROOT/data/profiles/$SP.tsv" > "$DIR/$SP.no_cenh3.tsv"
tail -n +2 "$DIR/CENH3.profile.tsv" >> "$DIR/$SP.no_cenh3.tsv"
mv "$DIR/$SP.no_cenh3.tsv" "$ROOT/data/profiles/$SP.tsv"

"$PY" "$ROOT/code/tracks/metaprofile_perchrom.py"   --dir "$DIR"   --sizes "$DIR/chromosomes.sizes"   --cen "$ROOT/data/centromeres/$SP.tsv"   --species "$SP"   --nbins 100   --tracks gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed,mCG:mCG.bed,mCHG:mCHG.bed,CENH3:CENH3.bed   --out "$ROOT/data/profiles/${SP}_perchrom.tsv"


# Keep processed BAM/coverage and remove only downloaded raw ChIP FASTQs.
rm -f "$DIR/epi_reads/${RUN}_1.fastq.gz" "$DIR/epi_reads/${RUN}_2.fastq.gz"

echo "[rcanina CENH3] done: $DIR/CENH3.bed, data/profiles/$SP.tsv and data/profiles/${SP}_perchrom.tsv updated"
