#!/usr/bin/env bash
# Driver: download inputs for one species, compute its TEL->CEN meta-profile.
#   ./code/tracks/run_species.sh <sp> [--keep-fasta]
#
# Each prep_<sp>() leaves in scratch/<sp>/:  genome.fa (nuclear chroms, indexed),
# genes.gff3.gz, and optionally te.gff3.gz / trf_split/*.dat.  compute_tracks.sh
# then writes data/profiles/<sp>.tsv.  The genome FASTA is deleted afterwards (disk
# discipline) unless --keep-fasta.
#
# Centromere strategy:
#   satellite species (athaliana,osativa,zmays) : CEN = centromeric-satellite
#       array, called from a TRF period band (CEN_MODE=auto). Independent of the
#       gene/TE display tracks.
#   satellite-free species                      : CEN = pericentromeric
#       heterochromatin peak = TE-rich x gene-poor (CEN_MODE=hetero). Gene
#       density then remains the independent walled-vs-naked diagnostic; for
#       "naked" species the signal is flat, correctly yielding a flat profile.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export PY=python3            # base env: numpy/pandas/pysam
DATASETS=datasets
ENS="http://ftp.ensemblgenomes.org/pub/plants/release-60"   # http: host fails https cert here

SP="${1:?usage: run_species.sh <sp>}"; shift || true
KEEP_FASTA=0; [ "${1:-}" = "--keep-fasta" ] && KEEP_FASTA=1
DIR="$ROOT/scratch/$SP"; mkdir -p "$DIR"; cd "$DIR"

# ---- helpers --------------------------------------------------------------
keep_chroms () {  # $1 = regex on sequence ID
  [ -f genome.fa ] || zcat -f genome.fasta.gz | seqkit grep -r -p "$1" > genome.fa
  samtools faidx genome.fa
}
run_trf () {      # per-chromosome TRF (maxperiod 500), concurrency $2
  local maxp="${1:-500}" jobs="${2:-6}"
  mkdir -p trf_split
  for chr in $(cut -f1 genome.fa.fai); do
    [ -f "trf_split/$chr.dat" ] && continue
    samtools faidx genome.fa "$chr" > "trf_split/$chr.fa"
  done
  ( cd trf_split && ls *.fa | sed 's/\.fa$//' \
      | xargs -P "$jobs" -I{} sh -c \
        'trf "{}.fa" 2 7 7 80 10 50 '"$maxp"' -h -d -ngs > "{}.dat" 2> "{}.trflog" || true' )
}
ens () {          # $1 genome path, $2 gff path (relative to $ENS/{fasta,gff3})
  [ -f genome.fasta.gz ] || wget -q "$ENS/fasta/$1" -O genome.fasta.gz
  [ -f genes.gff3.gz ]   || wget -q "$ENS/gff3/$2"  -O genes.gff3.gz
}

# ---- per-species preparation ---------------------------------------------
case "$SP" in
athaliana)  # Col-CEN T2T + Araport11 genes + EDTA TE annotation (bundled)
  G=https://raw.githubusercontent.com/schatzlab/Col-CEN/main/v1.2
  [ -f genome.fasta.gz ] || wget -q "$G/Col-CEN_v1.2.fasta.gz" -O genome.fasta.gz
  [ -f genes.gff3.gz ]   || wget -q "$G/Col-CEN_v1.2_genes.araport11.gff3.gz" -O genes.gff3.gz
  [ -f te.gff3.gz ]      || wget -q "$G/t2t-col.20201227.fasta.mod.EDTA.TEanno.gff3.gz" -O te.gff3.gz
  keep_chroms '^Chr[1-5]$'; run_trf 500 6
  export TE_MODE=gff TE_GFF=te.gff3.gz W=50000 CENSAT_PMIN=150 CENSAT_PMAX=200 CEN_MODE=auto ;;
osativa)    # IRGSP-1.0 (Ensembl, soft-masked); CentO satellite
  ens oryza_sativa/dna/Oryza_sativa.IRGSP-1.0.dna_sm.toplevel.fa.gz \
      oryza_sativa/Oryza_sativa.IRGSP-1.0.60.gff3.gz
  keep_chroms '^(1|2|3|4|5|6|7|8|9|10|11|12)$'; run_trf 500 6
  export TE_MODE=softmask W=100000 CENSAT_PMIN=145 CENSAT_PMAX=175 CEN_MODE=auto ;;
zmays)      # B73 NAM v5 (Ensembl, soft-masked); CentC satellite
  ens zea_mays/dna/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna_sm.toplevel.fa.gz \
      zea_mays/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.60.gff3.gz
  keep_chroms '^(1|2|3|4|5|6|7|8|9|10)$'; run_trf 500 6
  export TE_MODE=softmask W=250000 CENSAT_PMIN=145 CENSAT_PMAX=185 CEN_MODE=auto ;;
taestivum)  # IWGSC RefSeq v1 (Ensembl, soft-masked); non-T2T, satellite collapsed
  ens triticum_aestivum/dna/Triticum_aestivum.IWGSC.dna_sm.toplevel.fa.gz \
      triticum_aestivum/Triticum_aestivum.IWGSC.60.gff3.gz
  keep_chroms '^(1|2|3|4|5|6|7)(A|B|D)$'
  export TE_MODE=softmask W=1000000 CEN_MODE=hetero ;;
slycopersicum) ens solanum_lycopersicum/dna/Solanum_lycopersicum.SL3.0.dna_sm.toplevel.fa.gz \
      solanum_lycopersicum/Solanum_lycopersicum.SL3.0.60.gff3.gz
  keep_chroms '^(1|2|3|4|5|6|7|8|9|10|11|12)$'
  export TE_MODE=softmask W=200000 CEN_MODE=hetero ;;
stuberosum) ens solanum_tuberosum/dna/Solanum_tuberosum.SolTub_3.0.dna_sm.toplevel.fa.gz \
      solanum_tuberosum/Solanum_tuberosum.SolTub_3.0.60.gff3.gz
  keep_chroms '^(1|2|3|4|5|6|7|8|9|10|11|12)$'
  export TE_MODE=softmask W=200000 CEN_MODE=hetero ;;
zjujuba)    # Dongzao T2T (NCBI GCF_031755915.1, soft-masked) + RefSeq genes
  if [ ! -f genome.fa ]; then
    "$DATASETS" download genome accession GCF_031755915.1 --include genome,gff3 --filename zj.zip
    unzip -o -q zj.zip -d zj_extract
    base=zj_extract/ncbi_dataset/data/GCF_031755915.1
    seqkit grep -r -p '^NC_0833(7[9]|8[0-9]|90)\.1$' "$base"/*_genomic.fna > genome.fa
    gzip -c "$base/genomic.gff" > genes.gff3.gz
  fi
  samtools faidx genome.fa
  export TE_MODE=softmask W=100000 CEN_MODE=hetero ;;
creinhardtii) ens chlamydomonas_reinhardtii/dna/Chlamydomonas_reinhardtii.Chlamydomonas_reinhardtii_v5.5.dna_sm.toplevel.fa.gz \
      chlamydomonas_reinhardtii/Chlamydomonas_reinhardtii.Chlamydomonas_reinhardtii_v5.5.60.gff3.gz
  keep_chroms '^(1|2|3|4|5|6|7|8|9|10|11|12|13|14|15|16|17)$'
  export TE_MODE=softmask W=20000 CEN_MODE=hetero ;;
ppatens)    ens physcomitrium_patens/dna/Physcomitrium_patens.Phypa_V3.dna_sm.toplevel.fa.gz \
      physcomitrium_patens/Physcomitrium_patens.Phypa_V3.60.gff3.gz
  keep_chroms '^([1-9]|1[0-9]|2[0-7])$'
  export TE_MODE=softmask W=100000 CEN_MODE=hetero ;;
mpolymorpha) ens marchantia_polymorpha/dna/Marchantia_polymorpha.MpTak1_v7.1.dna_sm.toplevel.fa.gz \
      marchantia_polymorpha/Marchantia_polymorpha.MpTak1_v7.1.60.gff3.gz
  keep_chroms '^[1-8]$'
  export TE_MODE=softmask W=100000 CEN_MODE=hetero ;;
# --- "Arabidopsis-type" localized-wall additions -------------------------
alyrata)    ens arabidopsis_lyrata/dna/Arabidopsis_lyrata.v.1.0.dna_sm.toplevel.fa.gz \
      arabidopsis_lyrata/Arabidopsis_lyrata.v.1.0.60.gff3.gz
  keep_chroms '^[1-8]$'
  export TE_MODE=softmask W=50000 CEN_MODE=hetero ;;
brapa)      ens brassica_rapa/dna/Brassica_rapa.Brapa_1.0.dna_sm.toplevel.fa.gz \
      brassica_rapa/Brassica_rapa.Brapa_1.0.60.gff3.gz
  keep_chroms '^A(0[1-9]|10)$'
  export TE_MODE=softmask W=100000 CEN_MODE=hetero ;;
bvulgaris)  ens beta_vulgaris/dna/Beta_vulgaris.RefBeet-1.2.2.dna_sm.toplevel.fa.gz \
      beta_vulgaris/Beta_vulgaris.RefBeet-1.2.2.60.gff3.gz
  keep_chroms '^[1-9]$'
  export TE_MODE=softmask W=100000 CEN_MODE=hetero ;;
bdistachyon) ens brachypodium_distachyon/dna/Brachypodium_distachyon.Brachypodium_distachyon_v3.0.dna_sm.toplevel.fa.gz \
      brachypodium_distachyon/Brachypodium_distachyon.Brachypodium_distachyon_v3.0.60.gff3.gz
  keep_chroms '^[1-5]$'
  export TE_MODE=softmask W=100000 CEN_MODE=hetero ;;
*) echo "unknown species: $SP"; exit 2 ;;
esac

export SP DIR GENE_FEAT=gene
bash "$ROOT/code/tracks/compute_tracks.sh"

if [ "$KEEP_FASTA" = 0 ]; then
  rm -f "$DIR"/genome.fa "$DIR"/genome.fasta.gz "$DIR"/trf_split/*.fa
  rm -rf "$DIR"/zj_extract "$DIR"/zj.zip
  echo "[$SP] cleaned FASTA (kept track beds)"
fi
