#!/usr/bin/env bash
# Map Chlorella sorokiniana NS4-2 CENH3 ChIP-seq from local NGDC/GSA FASTQs.
# Dataset: CRA007945; CRR934434 = NS_IP CENH3, CRR934435 = NS_input.
# Uses existing genome/annotation/FasTAN tracks; does not run windowmasker.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SP=chlorella_sorokiniana
DIR="$ROOT/scratch/$SP"
RAW="$ROOT/raw/$SP/cenh3_chip"
THREADS="${THREADS:-12}"
PY=python3


cd "$ROOT"
[ -s "$DIR/genome.fa" ] || { echo "[chlorella CENH3] missing $DIR/genome.fa"; exit 1; }
[ -s "$DIR/windows.bed" ] || { echo "[chlorella CENH3] missing $DIR/windows.bed"; exit 1; }
[ -s "$DIR/chrom.sizes" ] || { echo "[chlorella CENH3] missing $DIR/chrom.sizes"; exit 1; }
[ -s "$ROOT/data/centromeres/$SP.tsv" ] || { echo "[chlorella CENH3] missing data/centromeres/$SP.tsv"; exit 1; }
for f in "$RAW/CRR934434_f1.fq.gz" "$RAW/CRR934434_r2.fq.gz" "$RAW/CRR934435_f1.fq.gz" "$RAW/CRR934435_r2.fq.gz"; do
  [ -s "$f" ] || { echo "[chlorella CENH3] missing $f"; exit 1; }
done

if [ ! -f "$DIR/genome.fa.1.bt2" ] && [ ! -f "$DIR/genome.fa.1.bt2l" ]; then
  echo "[chlorella CENH3] building bowtie2 index"
  bowtie2-build --threads "$THREADS" -q "$DIR/genome.fa" "$DIR/genome.fa"
fi

mkdir -p "$DIR/epi_reads" logs

map_pair() {
  local run_id="$1"
  local mark="$2"
  local fq1="$3"
  local fq2="$4"
  local bam="$DIR/epi_reads/${run_id}.${mark}.bam"
  if [ -s "$bam" ] && [ -s "$bam.bai" ]; then
    echo "[chlorella CENH3] reuse $bam"
  else
    echo "[chlorella CENH3] mapping $run_id $mark"
    bowtie2 -p "$THREADS" --no-unal -x "$DIR/genome.fa" -1 "$fq1" -2 "$fq2" 2> "$DIR/epi_reads/${run_id}.${mark}.log" \
      | samtools view -b -f 0x2 - \
      | samtools sort -@ "$THREADS" -o "$bam" -
    samtools index "$bam"
  fi
  samtools view -c "$bam"
}

chip_total=$(map_pair CRR934434 CENH3 "$RAW/CRR934434_f1.fq.gz" "$RAW/CRR934434_r2.fq.gz" | tail -1)
input_total=$(map_pair CRR934435 INPUT "$RAW/CRR934435_f1.fq.gz" "$RAW/CRR934435_r2.fq.gz" | tail -1)
echo "[chlorella CENH3] aligned reads: CENH3=$chip_total INPUT=$input_total"

header_sizes="$DIR/epi_reads/CENH3.bam_header.sizes"
samtools view -H "$DIR/epi_reads/CRR934434.CENH3.bam" \
  | awk 'BEGIN{FS=OFS="\t"} /^@SQ/{sn=""; ln=""; for(i=1;i<=NF;i++){if($i ~ /^SN:/) sn=substr($i,4); if($i ~ /^LN:/) ln=substr($i,4)} if(sn!="" && ln!="") print sn,ln}' \
  > "$header_sizes"

bedtools coverage -sorted -g "$header_sizes" -a "$DIR/windows.bed" -b "$DIR/epi_reads/CRR934434.CENH3.bam" -counts \
  | awk -v T="$chip_total" 'BEGIN{OFS="\t"}{print $1,$2,$3,($4/T)*1e6}' \
  | sort -k1,1 -k2,2n > "$DIR/CENH3.bed"

bedtools coverage -sorted -g "$header_sizes" -a "$DIR/windows.bed" -b "$DIR/epi_reads/CRR934435.INPUT.bam" -counts \
  | awk -v T="$input_total" 'BEGIN{OFS="\t"}{print $1,$2,$3,($4/T)*1e6}' \
  | sort -k1,1 -k2,2n > "$DIR/INPUT.bed"

"$PY" - <<'PY2'
from pathlib import Path
import math
chip = Path('scratch/chlorella_sorokiniana/CENH3.bed').read_text().splitlines()
ctrl = Path('scratch/chlorella_sorokiniana/INPUT.bed').read_text().splitlines()
out = []
for a, b in zip(chip, ctrl):
    fa = a.split('\t'); fb = b.split('\t')
    assert fa[:3] == fb[:3]
    c = float(fa[3]); i = float(fb[3])
    out.append('\t'.join(fa[:3] + [f'{max(math.log2((c + 1.0) / (i + 1.0)), 0.0):.6g}']))
Path('scratch/chlorella_sorokiniana/CENH3_norm.bed').write_text('\n'.join(out) + '\n')
PY2

"$PY" code/tracks/metaprofile.py \
  --dir "$DIR" \
  --sizes "$DIR/chrom.sizes" \
  --cen "data/centromeres/$SP.tsv" \
  --species "$SP" \
  --nbins 100 \
  --tracks CENH3:CENH3_norm.bed \
  --out "$DIR/CENH3.profile.tsv"
awk 'BEGIN{FS=OFS="\t"} NR==1 || $4!="CENH3"' "data/profiles/$SP.tsv" > "$DIR/$SP.no_cenh3.tsv"
tail -n +2 "$DIR/CENH3.profile.tsv" >> "$DIR/$SP.no_cenh3.tsv"
mv "$DIR/$SP.no_cenh3.tsv" "data/profiles/$SP.tsv"


wc -l "$DIR/CENH3.bed" "$DIR/INPUT.bed" "$DIR/CENH3_norm.bed"
echo "[chlorella CENH3] done"
