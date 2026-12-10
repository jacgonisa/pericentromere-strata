# Bread wheat (taestivum, Chinese Spring CS-IAAS v1.1): crossovers vs the v2 pericentromere calls

Built by `code/recombination/recomb_prep_taestivum.py` (log: `prep.log`), then `code/recombination/recomb_profile.py taestivum`
(2026-12-10).

## Source
- **Population:** Chinese Spring x Renan (CsRe), genotyped on the TaBW280K Axiom array. Zenodo
  doi:10.5281/zenodo.4486612 (`csre_genotyping.zip`, md5 76b74fa8ef6fa340a8da1c9c051d6694; Kitt, Darrier, Rimbert,
  Sourdille, Paux). Population from Choulet et al. 2014 *Science*; array from Rimbert et al. 2018 *PLoS ONE*.
- **Data:** 79,564 SNPs with IWGSC RefSeq v1.0 positions and the IWGSC R1/R2a/C/R2b/R3 region label, by 406 lines.
  Genotypes are A/B/missing, with no heterozygous calls; 2.9% are missing.
- **Population type:** Zenodo calls the lines "Single Seed Descent individuals", i.e. RILs. I assumed **2 meioses per
  line**, so `# meioses=812`. Check: 63.4 crossovers per line gives a **3,172-cM map** (0.22 cM/Mb genome mean).
  The Danguy des Deserts 2021 CsRe meiotic map sums to ~3,440 cM over the same windows. Ours runs ~8% low, as
  expected if close double crossovers are missed and the lines are not fully inbred.

## Crossover calling
- **Marker QC on RefSeq v1.0 order** removed nothing. No marker had > 20% missing calls, and none was discordant with
  both neighbours in > 15% of lines. The deposited matrix is already curated.
- **Calling:** markers in OUR physical order after the lift, missing calls skipped, singleton flips removed. Each
  remaining A/B switch is one crossover, recorded as the interval between the flanking informative markers on
  CS-IAAS.
- **Output:** **25,753 crossovers**, median interval 934 kb.

## Lift: RefSeq v1.0 to CS-IAAS v1.1
- **Method:** `recomb_lift.py` on all 79,564 markers (+-250 bp, MAPQ >= 30, 6 threads). RefSeq v1.0 came from Ensembl
  Plants (GCA_900519105.1, per-chromosome FASTA, `sum`-checked) and was **deleted after lifting**.
- **Run one chromosome at a time**, each against only that chromosome of our assembly. Two reasons:
  - The marker was genetically mapped to that chromosome.
  - A whole-genome run would not work (see "Issue with the shared lift script" below).
- **Placed: 78,552 / 79,564 (98.7%).**
- **3,679 markers moved relative to the RefSeq v1.0 order.** Strand flips reach 16-18% on 3A and 3D, consistent with
  CS-IAAS re-orienting v1.0 scaffolds.
- **All 3,679 moved markers are kept,** because I call crossovers in our order. Not one marker was genotype-discordant
  with both of its new neighbours (> 15% of lines), so nothing was dropped as out of physical order.
- `markers_lifted.tsv` holds every marker's old and new position, MAPQ and strand.

### Lift-bias check (`lift_bias.tsv`, `lift_bias_chrom.tsv`)
- **No lift bias against pericentromeres.** Markers are placed slightly *more* often inside the v2 call than outside:
  **99.4% vs 98.3%**.
- **The share of crossovers inside the call is unchanged.** Calling on all QC markers in RefSeq v1.0 coordinates,
  then carrying the intervals over by interpolation, gives 26,680 crossovers with **20.25%** inside the call. After
  the lift it is 25,753 with **20.37%**.

## Results (`compare_chrom.tsv`, medians over 21 chromosomes)

| | value |
|---|---|
| call share of chromosome length | 0.73 |
| call share of crossovers | 0.21 |
| density inside / outside the call | **0.092** (0.044 on 4B to 0.15 on 2D; 6B 1.32, see below) |
| low-recombination region (LRR: < 0.25 x chromosome mean, smoothed 5 windows) | 164 Mb |
| v2 call length | 492 Mb |
| Jaccard(LRR, call) | 0.37 |

**Density by zone** (cM/Mb, median over chromosomes): outside the call 0.69, call minus LRR 0.095, LRR 0.007.

**Density against distance from the call edge** (median over 42 edges, relative to the chromosome mean; + = inside):

| Mb from edge | -15..-10 | -10..-5 | -5..0 | 0..+5 | +5..+10 | +10..+15 | +15..+20 | +25..+30 | +40..+60 | +80..+100 | +140..+160 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| density | 1.44 | 1.47 | 1.62 | 0.80 | 0.50 | 0.48 | 0.48 | 0.41 | 0.33 | 0.20 | 0.11 |

(5-Mb bins up to +30, then 20-Mb bins.)

**The call edges track the IWGSC recombination-based region boundaries** (`iwgsc_regions_vs_call.tsv`). The R1/R2a
and R2b/R3 boundaries were taken from the marker labels in the deposited table and lifted to our assembly. The
median distance from each call edge to the corresponding boundary is **11 Mb (left) and 8 Mb (right)**, against
arms of 200-400 Mb.

### Second check: Danguy des Deserts 2021 S12
This uses the CsRe meiotic map in 4-Mb windows (Danguy des Deserts et al. 2021 *GBE* 13:evab152, Zenodo
doi:10.5281/zenodo.4486586, S12; `danguy_S12_compare.tsv`), with window edges carried to our assembly by
interpolation.
- **Profile shape:** Spearman correlation with our density over 3,481 windows is **0.90** (0.78-0.97 per chromosome).
- **Inside vs outside the call:** mean cM/Mb is 0.070 vs 0.693 for S12 and 0.064 vs 0.577 for ours. Both give about
  10x lower density inside the call.
- **This is not independent data.** S12 comes from the same CsRe population, processed separately and with its own
  genetic map.

## Reading
- **In wheat, the v2 calls coincide with the crossover-poor domain.** Density falls by half right at the call edge,
  from ~1.6x the chromosome mean to 0.8x within 5 Mb. It is already ~0.5x by 5-10 Mb inside, and keeps falling
  towards the centromere.
- **Away from the edges, the inside of the call is ~7x poorer in crossovers than the outside** (call minus LRR 0.095
  vs 0.69 cM/Mb).
- **The call edges sit within ~10 Mb of the IWGSC R1/R2a and R2b/R3 boundaries,** which were themselves defined from
  CsRe recombination.
- **The strict LRR (< 0.25x mean) is narrower than the call** (164 vs 492 Mb, all edge differences negative). This is
  partly a threshold effect: the wheat chromosome mean is dominated by the hyper-recombining distal ~10-15%, so even
  the outer call (~14% of the outside density) clears 0.25x on many chromosomes.
- **Chromosome exceptions:**
  - **6B: the v2 call is not pericentromeric.** It covers 26.8-200.8 Mb on the short arm, while the centromere is at
    338-344 Mb. Density inside it is 1.3x the outside, Jaccard with the LRR is 0, and the LRR (290-464 Mb) lies
    around the real centromere. The 6B call looks wrong, or it caught a different feature.
  - **Edges that run well past the R2b/R3 boundary** into a still-recombining region: 2B (+92 Mb), 4B (+65 Mb) and
    4D (+46 Mb).
  - **Edges set well inside the boundary:** 7B on both sides (+65 Mb left, -76 Mb right), and 1D, 2A, 2D and 7D
    on the left (+22 to +45 Mb).
  - 4A's left edge sits 35 Mb outside its R1/R2a boundary (the 4A call starts at 6.4 Mb).

## Files
- `events.tsv`: 25,753 crossover intervals on CS-IAAS v1.1, `# meioses=812`
- `markers_lifted.tsv`: lifted markers
- `lift_bias.tsv`, `lift_bias_chrom.tsv`: placement and crossover share before and after the lift
- `iwgsc_regions_vs_call.tsv`: IWGSC region boundaries vs call edges
- `danguy_S12_compare.tsv`: the S12 comparison
- `co_windows.bed`, `co_profile.tsv`, `compare_chrom.tsv`: outputs of `recomb_profile.py`
- Zone and edge tables in this README: `scratch/recomb/helpers_osativa_taestivum/{zones_ricewheat,edge}.py taestivum` (edge.py takes a step in Mb and a number of bins: rice 1 6, wheat 5 6 and 20 8)
- Downloads kept: `scratch/recomb/refs/csre/` (2.5 MB zip) and `scratch/recomb/refs/danguy/S12.txt`. RefSeq v1.0 is
  deleted. To rerun the lift, the prep script needs it back in `scratch/recomb/refs/refseqv1/refseqv1.fa`; it reuses
  `markers_lifted.tsv` if that file is present.

## Issue with the shared lift script (reported, not edited)
`recomb_lift.py` runs `minimap2 -x sr` without `-I`. For a target over 8 Gb, such as the 14.5-Gb CS-IAAS,
minimap2 splits the index into parts, and the MAPQ is then computed per part rather than genome-wide. Its
`low MAPQ/cover` counter also counts every failing PAF line, including supplementary ones, not every query. As a
result, "unaligned" can come out negative (e.g. -183 in the rice log).
