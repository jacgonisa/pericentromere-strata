# Ziziphus jujuba Dongzao T2T (GCF_031755915.1): crossovers re-called from the Yan et al. 2022 F1 reads

**Status (2026-12-11): finished.** Stage 1 finished at 03:57 (140 F1), stage 2 and `recomb_profile.py zjujuba` at
04:06; the profile was rerun at 2026-12-11 with `span.bed` (see "Results"). Jujube is in `summary.tsv`, Table S3,
Figs 3a and S2, the main text and Methods S1.

## Source
- **Paper.** Yan F et al. 2022 Front Plant Sci 13:1001850, doi:10.3389/fpls.2022.1001850 (PMC9582850). JMS2
  (female, a male-sterile cultivar) x Jiaocheng 5 (male), 140 F1, whole-genome resequencing.
- **Paper's maps.** JoinMap 5, Kosambi:
  - female 1,842 cM, 5,097 markers
  - male 1,814 cM, 6,300 markers
  - integrated 1,713 cM, 8,684 markers
- **Why the reads.** No marker table was published: the Frontiers article has no supplement, Europe PMC lists none,
  and the data statement names only the reads. So crossovers are re-called from the reads.
- **Reads.** ENA/SRA PRJNA877294, 142 runs, HiSeq 2500, 150-bp PE.
  - Female parent: sample_alias FJMS = SRR21452033 (6.76 Gbp).
  - Male parent: MJ5 = SRR21452034 (6.62 Gbp).
  - The parents are named in ENA by sample_alias (F = female JMS2, M = male Jiaocheng 5 "J5"). The rest are 140 F1
    (aliases H1-H150 and H3J1-H3J23).
- **No lift.** All reads are aligned directly to our assembly (GCF_031755915.1), so there is no lift
  and no lift bias.

## Pipeline (code/recombination/recomb_prep_zjujuba*.sh/.py; driver `code/recombination/recomb_prep_zjujuba.sh`)
- **Stage 0** (`_0_parents.sh`, `_markers.py`).
  - Parents: minimap2 -ax sr, then MAPQ >= 20, primary, duplicates removed (`_lib.sh`). After filtering, 28.1 M
    reads for the female and 26.8 M for the male, a median depth of 10x each. Duplicates were 20% and 19%.
  - Minimap2 was used instead of bowtie2 because it used 2.2x less CPU on a 100k-pair test and gave more
    MAPQ >= 20 reads. The machine is shared.
  - Joint `bcftools mpileup | call -m` on both parents gave 5.27 M variants.
  - Marker filters:
    - biallelic SNP, QUAL >= 30, MQ >= 40
    - each parent's depth 5-20 (0.5-2x median)
    - het parent: 0/1 with >= 3 reads of each allele, allele fraction 0.2-0.8
    - hom parent: >= 8 reads, none of the other allele
  - Marker classes:
    - **F** (female het / male hom, "lm x ll"): 679,420
    - **M** (male het / female hom, "nn x np"): 753,984
    - **AB** (both hom, different; pedigree QC only): 166,829
  - A <10-bp "variant cluster" filter was tried first and dropped. It removed 40% of the markers, mostly in
    divergent, variant-dense sequence, which means preferentially in pericentromeres.
  - The F1 are counted at all 4.79 M biallelic QUAL >= 20 SNP sites (`sites.pos.gz`), so the marker filters can be
    changed without re-running stage 1.
- **Stage 1** (`_1_f1.sh`, resumable background job). For each F1:
  1. ENA https download (md5-checked, resumed, retried).
  2. minimap2 alignment, with the same filters as the parents.
  3. `bcftools mpileup -T sites.pos.gz -a AD` writes `counts/<run>.tsv.gz` (~19 MB).
  4. FASTQ and BAM are deleted, then `done/<run>.done` is written.

  Typical F1: 5.2 M reads after filters (~2.4x at covered sites), 3.9 M of the 4.79 M sites covered.
- **Stage 2** (`_2_crossovers.py`, details in its docstring). Per parent and chromosome:
  1. **Read evidence.** Each F1 read gives a log-likelihood ratio at each marker. One read of the parent-specific
     allele counts +3. Each read of the shared allele counts -0.69.
  2. **Phasing from co-segregation.** Markers are phased by a greedy sliding-window vote of the F1 states (K = 40),
     then a two-sided re-vote. Phase blocks are restarted and re-oriented when the window cannot extend.
  3. **Re-phasing.** Twice, every marker is re-phased from conservative per-F1 haplotypes. Markers that do not follow
     the haplotypes are dropped.
  4. **HMM.** A two-state Viterbi HMM per F1, with switch probability from 4.6e-8/bp.
  5. **Segment cleaning.**
     - Every internal segment < 2 Mb is merged into its flanks. Double crossovers < 2 Mb (~10 cM) apart are
       implausible with interference. On the real F1 such segments were artefacts: dense 0.1-0.3 Mb blocks of
       opposite-homolog reads recurring at one place in several F1.
     - Chromosome-end segments < 1 Mb are merged only if weakly supported (summed evidence < 12 or < 5 independent
       2-kb loci).
  6. **Crossover interval.** From the last to the first marker with strong evidence (a read of the specific allele,
     or >= 3 shared-allele reads) on either side of the switch.
  7. **Linkage breaks.** A 1-Mb window holding > 0.3 switches per F1 (> 30 cM/Mb, implausible for crossovers) is
     reported in `linkage_breaks.tsv`, and the switches there are dropped (see below).
  8. **Pedigree QC before phasing.** At AB sites the male-allele fraction must be 0.35-0.65, and each parent's
     specific-allele fraction must be >= 0.08. F1 with crossover counts at |robust z| > 4 are removed and the
     calling is redone.

  **Outputs** (data/recombination/zjujuba/):
  - `events.tsv`: both meioses, with `# meioses=2 x F1 kept`
  - `events_by_parent.tsv`: parent, F1 run
  - `f1_qc.tsv`
  - `blind_regions.tsv`: gaps > 1 Mb without used markers, per parent
  - `parent_inout.tsv`: per parent and chromosome, density inside vs outside the v2 call
  - `linkage_breaks.tsv`
  - `haplotypes_[FM].npz`
  - `stage2.log`
  - `f1_haplotypes_<chrom>.png`: diagnostic plot

## Validation on simulated F1 (`simulation/`, `--simulate 140`)
**Set-up.**
- Real marker positions.
- Real-like depth: Poisson around 2.6x, with gamma-distributed per-F1 depth.
- Random true phases.
- Crossovers: Poisson(1.5) per chromosome per meiosis, none closer than 5 Mb.
- 0.5% read error, and 3% bad markers (their y allele is in half of the F1, whatever the haplotype).

**Results** (final code, `simulation/stage2_sim.log`):

| Measure | Female | Male |
|---|---|---|
| Sensitivity | 0.957 | 0.969 |
| Precision | 0.995 | 1.000 |
| Median interval width | 15 kb | 12 kb |
| 90th-percentile interval width | 281 kb | 281 kb |

- The true crossover lay outside the called interval in 4% of cases, by a median of 2-3 kb.
- No false linkage break was called.

**Detection is lower inside the v2 calls.** Female 0.89 inside vs 0.98 outside; male 0.92 vs 0.98. Most of the
difference comes from three calls at chromosome ends with almost no markers:

| Call | Female sensitivity | Male sensitivity |
|---|---|---|
| NC_083384.1, 0-3.8 Mb | 0.43 | 0.72 |
| NC_083386.1, 0-0.9 Mb | 0 | 0 |
| NC_083389.1, 0-4.7 Mb | 0.61 | 0.68 |

- NC_083385.1 (20.3-31.0 Mb, also terminal) is at 0.80-0.81.
- Every other call is at 0.95-1.00.
- Of the missed crossovers, 76-87% lie within 1 Mb of a chromosome end.

## Marker gaps: where the method is blind (analogue of the lift-bias check)
Marker density per kb, inside vs outside the call (F = female, M = male):

| Chromosome | Call (Mb) | F inside | F outside | M inside | M outside |
|---|---|---|---|---|---|
| NC_083380.1 | 21.4-23.6 | | | 0.24 | 2.0 |
| NC_083381.1 | 0-10.8 | 0.08 | 1.1 | | |
| NC_083384.1 | 0-3.8 | 0.03 | 1.2 | 0.04 | 2.5 |
| NC_083385.1 | 20.3-31.0 | 0.62 | 1.8 | | |
| NC_083386.1 | 0-0.9 | 0 | | 0 | |
| NC_083387.1 | 13.8-19.3 | | | 0.45 | 1.6 |
| NC_083389.1 | 0-4.7 | 0.02 | 2.1 | 0.26 | 1.2 |
| NC_083390.1 | 7.0-15.0 | 0.02 | 1.5 | | |

- In every other call the markers are as dense as or denser than outside (1.2-6 per kb).
- These are runs of homozygosity in one parent, or sequence where the filters fail.
- **Interior gaps.** A crossover in an interior gap is still found. Its interval spans the gap, and
  `recomb_profile.py` spreads it by overlap.
- **Terminal gaps.** A crossover between a chromosome end and the first marker cannot be seen.
- **Consequences for the in/out comparison.** The density inside these terminal calls is underestimated:
  - NC_083386.1: by construction, no crossover can be seen in its 0.9-Mb call.
  - NC_083384.1 and NC_083389.1: partly underestimated.

  Read those three chromosomes in `compare_chrom.tsv` with `blind_regions.tsv` and `parent_inout.tsv`
  (`call_blind_frac`).

## Results (135 F1; `stage2.log`, `parent_inout.tsv`, `compare_chrom.tsv`)
- **Pedigree.** 135 of 140 F1 kept. Five carry no female alleles (male-allele fraction at AB sites 0.96-1.00,
  female-specific fraction <= 0.02) and are genetically the male parent (clones or mislabelled samples): SRR21451895
  (H150), SRR21451900 (H144), SRR21451929 (H97), SRR21451936 (H8), SRR21451954 (H28).
- **Markers phased.** 90.7-98.3% of each parent's markers per chromosome; no phase flipped on re-phasing.
- **Crossovers.** 2,426 in 270 meioses (`events.tsv`, `# meioses=270`); interval width median 5 kb, 90th percentile
  339 kb.

  | Meiosis | Mean crossovers | Per chromosome | Implied map | Paper (JoinMap) |
  |---|---|---|---|---|
  | Female | 8.51 | 0.71 | 851 cM | 1,842 cM |
  | Male | 9.46 | 0.79 | 946 cM | 1,814 cM |

  The published maps are about twice as long; JoinMap maps from low-depth genotypes inflate with genotyping errors.
  Our calls are conservative (simulated sensitivity 0.96-0.97), so densities are comparable along a chromosome but
  absolute rates are not claimed.
- **Linkage breaks** (`linkage_breaks.tsv`), dropped: female NC_083381.1 10.25-12.00 Mb (59 of 135 F1 switch) and
  male NC_083390.1 1.75-3.50 Mb (62 of 135). About half the F1 switching together fits a segment unlinked from the
  rest of the chromosome in that parent (heterozygous rearrangement or assembly order). The noisy 15-F1 breaks on
  NC_083389.1 and NC_083380.1 did not recur.
- **Span** (`span.bed`, `code/recombination/recomb_spans.py`): the stretch covered by both parents' used markers, 97.7% of the
  genome. It trims the terminal blind regions (`blind_regions.tsv`); NC_083386.1's 0.94-Mb terminal call lies
  entirely outside it (no marker in either parent over the first 1.1-1.2 Mb), so that chromosome contributes no
  inside-call density. Before the span was applied, NC_083386.1 read in/out = 0, an artefact.
- **Inside vs outside the v2 call** (`compare_chrom.tsv`, both parents pooled): pooled 0.56, chromosome median 0.48,
  range 0.07 (NC_083380.1, 2.2-Mb call) to 1.06 (NC_083389.1, terminal call with a female blind stretch).
  Contrast d = 1.6, so jujube is weakly walled and moderately depleted, between rice/Brachypodium and Arabidopsis.
- **No crossover-cold core.** The cold region (smoothed density < 0.25 x chromosome mean) is a single 0.1-Mb window
  at the centromere on 10 of 12 chromosomes (4.3 Mb on NC_083382.1, 1.1 Mb on NC_083389.1); median 2% of the call.
  Crossovers decline into the call without a cold plateau (Fig. S2a).
- **Caveats.** Detection inside the calls is 0.89-0.92 vs 0.98 outside in simulation, mostly in the terminal calls
  NC_083384.1, NC_083386.1 and NC_083389.1, so in/out is underestimated by up to ~10% there.
