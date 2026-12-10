#!/usr/bin/env bash
# Stage 0 of the jujube crossover re-calling: parental SNP markers on Dongzao T2T (GCF_031755915.1).
#
# Source: Yan F et al. 2022 Front Plant Sci 13:1001850, doi:10.3389/fpls.2022.1001850 (PMC9582850); reads
# ENA/SRA PRJNA877294. F1 of JMS2 (female, male-sterile; ENA sample_alias FJMS, run SRR21452033) x Jiaocheng 5
# (male; MJ5, SRR21452034); 140 F1 (sample_alias H* and H3J*). The paper aligned to Dongzao v1 with BWA/GATK and
# built JoinMap maps (female 1,842 cM, male 1,814 cM, integrated 1,713 cM; Kosambi). We re-call from the reads.
#
# Steps: download both parents (ENA https, md5-checked) -> minimap2 -ax sr to
# scratch/zjujuba/genome.fa -> MAPQ>=20, primary, duplicates removed -> bcftools mpileup/call -m jointly on the
# two parents (per chromosome) -> scripts/recomb_prep_zjujuba_markers.py writes the marker classes:
#   F  = het in female, hom in male   ("lm x ll"; tracks the female meiosis)
#   M  = hom in female, het in male   ("nn x np"; tracks the male meiosis)
#   AB = hom in both, different alleles (all F1 must be het; used only for pedigree QC)
# Outputs in scratch/recomb/zjujuba/: markers.tsv.gz, sites.pos.gz (all biallelic SNPs, QUAL >= 20: the F1 are
# counted there), parents.bcf, depth medians.
# The parent BAMs and FASTQs are deleted at the end (set KEEP_PARENTS=1 to keep).
#
# usage: bash scripts/recomb_prep_zjujuba_0_parents.sh [THREADS=12]
set -euo pipefail
source /mnt/ssd-4tb/REVIEW/scripts/recomb_prep_zjujuba_lib.sh
T=${1:-12}
cd "$W"; mkdir -p parents logs
make_ena_tsv
make_mm2_index
FEM=SRR21452033; MAL=SRR21452034
for r in $FEM $MAL; do
  if [ ! -s parents/$r.bam.bai ]; then
    fetch_run $r parents/fq
    echo "[$(date +%F' '%T)] align $r"
    align_run $r parents/fq parents/$r.bam "$T"
  fi
done

# parental depth medians: samtools depth -a over 1,000 evenly spaced 2-kb windows
if [ ! -s parents/depth_median.tsv ]; then
  awk -v OFS='\t' '{n=int($2/400000); for(i=0;i<n;i++){s=i*400000+100000; print $1,s,s+2000}}' "$REF.fai" > parents/depth_windows.bed
  "$SAMTOOLS" depth -a -Q 20 -b parents/depth_windows.bed parents/$FEM.bam parents/$MAL.bam \
    | awk '{print $3 > "parents/d_fem.txt"; print $4 > "parents/d_mal.txt"}'
  for s in fem mal; do sort -n parents/d_$s.txt | awk -v s=$s '{a[NR]=$1} END{print s"\t"a[int(NR/2)+1]}'; done > parents/depth_median.tsv
  rm -f parents/d_fem.txt parents/d_mal.txt
fi
cat parents/depth_median.tsv

# joint calling, one job per chromosome (at most $T in parallel)
mkdir -p parents/call
cut -f1 "$REF.fai" | xargs -P "$T" -I{} bash -c '
  c={}; o=parents/call/$c.bcf
  [ -s $o.csi ] && exit 0
  '"$BCFTOOLS"' mpileup -f '"$REF"' -r $c -q 20 -Q 20 -a AD,DP --skip-indels -d 500 -Ou \
      parents/'"$FEM"'.bam parents/'"$MAL"'.bam 2>/dev/null \
    | '"$BCFTOOLS"' call -m -v -Ob -o $o && '"$BCFTOOLS"' index $o'
"$BCFTOOLS" concat -Ob -o parents.bcf $(cut -f1 "$REF.fai" | sed 's#^#parents/call/#; s#$#.bcf#') && "$BCFTOOLS" index -f parents.bcf

/home/jg2070/miniforge3/bin/python3 "$REPO/scripts/recomb_prep_zjujuba_markers.py"

if [ "${KEEP_PARENTS:-0}" != 1 ]; then rm -rf parents/fq parents/*.bam parents/*.bam.bai parents/call; fi
echo "[$(date +%F' '%T)] stage 0 done"
