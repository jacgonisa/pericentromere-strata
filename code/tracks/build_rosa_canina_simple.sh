#!/usr/bin/env bash
# Rosa canina S27 (GCA_051942975.1) genomic tracks: 100-kb windows, GC, gene (Mercator GFFs in raw/rosa_canina/),
# TE (EDTA intact GFF via build_rosa_edta_te.py), FasTAN arrays; satellite = dominant 90-220 bp period band (+-10%).
# Writes scratch/rcanina/*.bed, data/centromeres/rcanina.tsv (satellite peak), data/profiles/rcanina.tsv, data/profiles/rcanina_perchrom.tsv.
# Manually placed inputs (raw/rosa_canina/): rosCan_S27_*_mercator_annotation.gff3.gz, rosCan_4n.fasta.mod.EDTA.intact.gff3.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY="${PY:-python3}"
FASTAN="${FASTAN:-FasTAN}"
TANBED="${TANBED:-tanbed}"
THREADS="${THREADS:-12}"
SP=rcanina
DIR="$ROOT/scratch/$SP"
RAW="$ROOT/raw/rosa_canina"
mkdir -p "$DIR" "$RAW"
cd "$DIR"

fetch() {
  local url="$1" out="$2"
  if [ ! -s "$out" ]; then
    echo "[rcanina] downloading $(basename "$out")"
    curl -L --retry 3 --retry-delay 5 "$url" -o "$out"
  fi
}

fetch 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/051/942/975/GCA_051942975.1_ASM5194297v1/GCA_051942975.1_ASM5194297v1_genomic.fna.gz' "$RAW/rosCan_S27_v1.fasta.gz"
fetch 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/051/942/975/GCA_051942975.1_ASM5194297v1/GCA_051942975.1_ASM5194297v1_assembly_report.txt' "$RAW/GCA_051942975.1_ASM5194297v1_assembly_report.txt"
fetch 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09171-z/MediaObjects/41586_2025_9171_MOESM3_ESM.zip' "$RAW/41586_2025_9171_MOESM3_ESM.zip"

if [ ! -s genome.fa ]; then
  echo "[rcanina] unpacking S27 genome"
  gzip -dc "$RAW/rosCan_S27_v1.fasta.gz" > genome.fa
fi
samtools faidx genome.fa
cut -f1,2 genome.fa.fai > chrom.sizes

if [ ! -s chrom_name_map.tsv ] && [ -s "$RAW/GCA_051942975.1_ASM5194297v1_assembly_report.txt" ]; then
  awk 'BEGIN{FS=OFS="\t"; print "accession","name","group","subgenome","length"}
    /^#/ {next}
    $2=="assembled-molecule" {
      group=$1; sub(/^Rca/,"",group); sub(/_.*/,"",group)
      n=split($1,a,"_"); subgenome=a[2]; for(i=3;i<=n;i++) subgenome=subgenome"_"a[i]
      print $5,$1,group,subgenome,$9
    }' "$RAW/GCA_051942975.1_ASM5194297v1_assembly_report.txt" > chrom_name_map.tsv
fi
if [ -s chrom_name_map.tsv ]; then
  awk 'BEGIN{FS=OFS="\t"} NR>1 {print $1,$5}' chrom_name_map.tsv > chromosomes.sizes
else
  cp chrom.sizes chromosomes.sizes
fi
SIZES=chromosomes.sizes

if [ ! -s genes.gff3.gz ] && ls "$RAW"/rosCan_S27_*_mercator_annotation.gff3.gz >/dev/null 2>&1; then
  echo "[rcanina] concatenating and remapping uploaded subgenome gene annotations"
  "$PY" - chrom_name_map.tsv "$RAW"/rosCan_S27_*_mercator_annotation.gff3.gz <<'PYCODE' | gzip -c > genes.gff3.gz
import csv
import gzip
import sys

map_path = sys.argv[1]
gff_paths = sys.argv[2:]
name_to_accession = {}
length_by_name = {}
valid_accessions = set()
with open(map_path, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        name_to_accession[row["name"]] = row["accession"]
        length_by_name[row["name"]] = int(row["length"])
        valid_accessions.add(row["accession"])

seen_seqids = set()
for path in gff_paths:
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 9:
                    seen_seqids.add(fields[0])
copy_s1_h1_to_h2 = not any(seqid.endswith("_S1_h2") for seqid in seen_seqids)

for path in gff_paths:
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            source_name = fields[0]
            fields[0] = name_to_accession.get(source_name, source_name)
            if fields[0] in valid_accessions:
                print("\t".join(fields))
            if copy_s1_h1_to_h2 and source_name.endswith("_S1_h1"):
                target_name = source_name.replace("_S1_h1", "_S1_h2")
                target_accession = name_to_accession.get(target_name)
                target_len = length_by_name.get(target_name)
                if target_accession and target_len and int(fields[3]) <= target_len:
                    duplicate = fields.copy()
                    duplicate[0] = target_accession
                    if int(duplicate[4]) > target_len:
                        duplicate[4] = str(target_len)
                    print("\t".join(duplicate))
PYCODE
fi

W="${W:-100000}"
bedtools makewindows -g "$SIZES" -w "$W" | sort -k1,1 -k2,2n > windows.bed

bedtools nuc -fi genome.fa -bed windows.bed 2>/dev/null | tail -n +2 \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$5}' | sort -k1,1 -k2,2n > gc.bed

# Gene models: Mercator GFFs are per subgenome. Use gene rows when present; otherwise mRNA/CDS rows.
if [ -s genes.gff3.gz ] && { [ ! -s genes.bed ] || [ genes.gff3.gz -nt genes.bed ]; }; then
  zcat genes.gff3.gz | awk -F'\t' 'BEGIN{OFS="\t"} $3=="gene"{print $1,$4-1,$5}' \
    | sort -k1,1 -k2,2n | bedtools merge -i - > genes.bed
  if [ ! -s genes.bed ]; then
    zcat genes.gff3.gz | awk -F'\t' 'BEGIN{OFS="\t"} $3~/mRNA|transcript|CDS/{print $1,$4-1,$5}' \
      | sort -k1,1 -k2,2n | bedtools merge -i - > genes.bed
  fi
fi
if [ -s genes.bed ] && { [ ! -s genecov.bed ] || [ genes.bed -nt genecov.bed ] || [ windows.bed -nt genecov.bed ]; }; then
  bedtools coverage -a windows.bed -b genes.bed 2>/dev/null \
    | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > genecov.bed
elif [ ! -s genes.bed ]; then
  echo "[rcanina] WARNING: no gene GFF accessible; gene density set to NA/0 placeholder"
  awk 'BEGIN{OFS="\t"}{print $1,$2,$3,0}' windows.bed > genecov.bed
fi

# TE/repeat density: prefer the user-provided EDTA intact annotation when present.
if [ -s "$RAW/rosCan_4n.fasta.mod.EDTA.intact.gff3" ]; then
  echo "[rcanina] TE density = EDTA intact annotation"
  "$PY" "$ROOT/code/tracks/build_rosa_edta_te.py"
elif [ ! -s tecov.bed ]; then
  echo "[rcanina] TE/repeat proxy = all FasTAN tandem arrays (no TE GFF available)"
fi

if [ ! -s tan_arrays.bed ]; then
  echo "[rcanina] running FasTAN"
  "$FASTAN" -T"$THREADS" genome.fa tan 2>fastan.log
  "$TANBED" tan.1aln 2>/dev/null \
    | awk -F'\t' 'BEGIN{OFS="\t"}{split($1,a," "); print a[1],$2,$3,$4,$5}' > tan_arrays.bed
fi

if [ ! -s tecov.bed ]; then
  cut -f1,2,3 tan_arrays.bed | sort -k1,1 -k2,2n | bedtools merge -i - > all_tandem.bed
  bedtools coverage -a windows.bed -b all_tandem.bed 2>/dev/null \
    | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > tecov.bed
fi

# CANR4-like satellite: dominant centromeric-period tandem arrays in 90-220 bp band.
awk '$3>$2 && $4>=90 && $4<=220 {bp[$4]+=$3-$2} END{for(p in bp) print p,bp[p]}' tan_arrays.bed \
  | sort -k2,2nr > fastan_period_bp.tsv
read P BP < <(head -1 fastan_period_bp.tsv)
P=${P:-0}; BP=${BP:-0}; LO=$(( P*90/100 )); HI=$(( P*110/100 ))
echo -e "period\tbp\tlo\thi\n$P\t$BP\t$LO\t$HI" > fastan_satellite_band.tsv
awk -v lo="$LO" -v hi="$HI" '$4>=lo && $4<=hi' tan_arrays.bed \
  | sort -k1,1 -k2,2n | cut -f1,2,3 | bedtools merge -i - > censat.bed
bedtools coverage -a windows.bed -b censat.bed 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > satcov.bed
cp satcov.bed censatcov.bed

# Fold each chromosome around the strongest satellite/FasTAN band. This is only for a genomic diagnostic.
"$PY" "$ROOT/code/tracks/call_cen.py" --signal censatcov.bed --frac 0.25 --smooth 3 > "$ROOT/data/centromeres/$SP.tsv"
"$PY" "$ROOT/code/tracks/metaprofile.py" --dir "$DIR" --sizes "$SIZES" \
  --cen "$ROOT/data/centromeres/$SP.tsv" --species "$SP" --nbins 100 \
  --tracks gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed \
  --out "$ROOT/data/profiles/$SP.tsv"
"$PY" "$ROOT/code/tracks/metaprofile_perchrom.py" --dir "$DIR" --sizes "$SIZES" \
  --cen "$ROOT/data/centromeres/$SP.tsv" --species "$SP" --nbins 100 \
  --tracks gene:genecov.bed,TE:tecov.bed,satellite:satcov.bed,GC:gc.bed \
  --out "$ROOT/data/profiles/${SP}_perchrom.tsv"

echo "[rcanina] wrote data/profiles/$SP.tsv and data/profiles/${SP}_perchrom.tsv"
