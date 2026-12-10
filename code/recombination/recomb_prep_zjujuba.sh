#!/usr/bin/env bash
# Jujube (Ziziphus jujuba, Dongzao T2T GCF_031755915.1) crossovers for the recombination check of the pericentromere
# calls (brief scratch/recomb/BRIEF.md; approved by Jacob 2026-12-10). End-to-end driver of the three stages.
#
# Source: Yan F et al. 2022 Front Plant Sci 13:1001850, doi:10.3389/fpls.2022.1001850 (PMC9582850). No marker table
# was published, so crossovers are re-called from the reads: ENA/SRA PRJNA877294, 140 F1 of JMS2 (female, FJMS,
# SRR21452033) x Jiaocheng 5 (male, MJ5, SRR21452034), Illumina 150-bp PE, ~10x parents, ~2.4x F1 after filtering.
# Nothing is lifted: reads are aligned directly to our assembly (scratch/zjujuba/genome.fa).
#   stage 0  recomb_prep_zjujuba_0_parents.sh (+ _markers.py): parent alignment, joint calling, marker classes
#   stage 1  recomb_prep_zjujuba_1_f1.sh: per-F1 download -> align -> allele counts at the parental SNPs -> delete
#   stage 2  recomb_prep_zjujuba_2_crossovers.py: phasing from co-segregation, HMM per F1, crossovers, QC
#   then     scripts/recomb_profile.py zjujuba
# Shared functions: recomb_prep_zjujuba_lib.sh. Work dir scratch/recomb/zjujuba; results results/recombination/zjujuba.
set -euo pipefail
cd /mnt/ssd-4tb/REVIEW
PY=/home/jg2070/miniforge3/bin/python3
bash scripts/recomb_prep_zjujuba_0_parents.sh 12 > scratch/recomb/zjujuba/logs/stage0.log 2>&1
bash scripts/recomb_prep_zjujuba_1_f1.sh > scratch/recomb/zjujuba/logs/stage1.log 2>&1
$PY scripts/recomb_prep_zjujuba_2_crossovers.py --simulate 140 --outdir results/recombination/zjujuba/simulation
$PY scripts/recomb_prep_zjujuba_2_crossovers.py
$PY scripts/recomb_profile.py zjujuba
