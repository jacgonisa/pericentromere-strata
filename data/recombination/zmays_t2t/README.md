# Maize (Mo17 T2T, GCA_022117705.1): crossovers vs the v2 pericentromere calls

## How to rerun

1. `code/recombination/recomb_prep_zmays_t2t.py`
2. `code/recombination/recomb_prep_zmays_t2t_profile.sh` (2026-12-10).

Step 2 runs `code/recombination/recomb_profile.py zmays_t2t` unchanged except for the centromere path.
`config/centromeres/zmays_t2t.tsv` does not exist, so the copy reads `config/centromeres/zmays.tsv`, which holds the
Mo17 centromeres. A copy of `zmays.tsv` saved as `zmays_t2t.tsv` would let the shared script run directly.

## Source

**events.tsv** comes from Liu et al. 2015, BMC Genomics 16:1078, doi:10.1186/s12864-015-2242-5.
- File: Table S7 (Additional file 13, `MOESM13_ESM.xlsx`), sheet "syn10 (280 lines)".
- Population: IBM Syn10 doubled haploids (B73 x Mo17).
- Data: 280 lines x 6,618 bins on B73 RefGen_v2. Bin positions are bin centres at 25-kb steps; genotypes are A/B.
- Crossovers are called per line here (see the script docstring).
- Meioses: the authors correct the Syn10 map by a map-expansion factor of 6.5, so each line counts as about 6.5
  meioses' worth of crossovers. `# meioses=1820` (280 x 6.5) therefore gives cM/Mb on their adjusted, per-meiosis
  scale. The relative landscape does not depend on this choice.

**Second check:** Kianian et al. 2018, Nat Commun 9:2370, Supplementary Data 1.
- B73 x Mo17 backcrosses (257 meioses), 4,455 SNPs, with B73 v2 positions and male and female cM.
- Used by the genetic-map route with sex-averaged cM: `genetic_map_kianian2018.tsv`, `kianian_inout.tsv`,
  `kianian_summary.tsv`.

## Lift

- Old assembly: B73 v2 = Ensembl Plants release 17 AGPv2, chromosomes 1–10, checksums verified.
- Lifted to Mo17 with `recomb_lift.py --chrom-map 1..10`.
- A bin's nominal point is a 25-kb-resolution centre and often sits in a B73-specific TE. So each bin is lifted from
  up to 19 anchors within ±25 kb, below the bin resolution (see the docstring).
- Placement at the nominal point alone would have been 46% (3,074 of 6,618); with the anchors it is 91%.

| step | n |
|---|---|
| bins | 6,618 |
| placed (anchors within ±25 kb) | 6,010 |
| dropped: linkage group 11 (a separate 7-bin chr7 group) | 7 |
| dropped: chr8-named bins in linkage group 2 | 4 |
| dropped: unplaced | 605 |
| dropped: cM order disagrees with Mo17 order | 310 |
| bins used | 5,692 |
| crossovers on B73 v2 (all bins, linkage order) | 31,092 |
| crossovers on Mo17 (events.tsv) | 30,375 |

For comparison, the paper reports 35,128 breakpoints. The 31,092 counted here exclude singleton flips.

Kianian SNPs:
- 4,455 SNPs.
- 3,580 placed at the SNP itself; 4,306 placed with anchors within ±10 kb.
- 120 dropped for order.
- 4,186 used.

## Lift-bias check (lift_bias.tsv)

Unplaced bins are put inside or outside the call by interpolating between kept bins.

| measure | inside call | outside call |
|---|---|---|
| bin placement rate | 89.6% (2,986/3,332) | 92.1% (3,016/3,275) |
| bins used after the order filter | 84.4% | 87.9% |
| crossovers kept, Mo17 vs B73 | 98.0% (11,271 of 11,496) | 97.5% (19,104 of 19,596) |

Marker density inside/outside the call is 0.40 on B73 (over the B73 extent of the call) and 0.41 on Mo17. So the lift
does not thin the calls; crossovers are neither lost nor gained inside them.

Exception: **chr6**.
- Only 58.5% of in-call bins are placed there, and 78% of in-call crossovers are kept.
- Mo17 chr6 is 201.7 Mb against 169.2 Mb for B73 v2. The Mo17 call (14.0–80.4 Mb) contains marker deserts at
  16.7–46.6 and 76.0–101.9 Mb that have no B73 v2 bins.
- So chr6's in-call density rests on little data.

Mo17 chr8 also has a 24-Mb marker desert at 163.9–188.3 Mb, outside the call.

## recomb_profile (compare_chrom.tsv; medians over chromosomes)

| metric | median |
|---|---|
| call share of length | 0.766 |
| call share of crossovers | 0.364 |
| density in/out ratio | 0.209 |
| low-recombination region (LRR) | 36.6 Mb |
| v2 call | 156.7 Mb |
| Jaccard LRR vs call | 0.208 |

Per chromosome, the in/out ratio ranges from 0.08 (chr6) to 0.36 (chr8). The LRR is narrower than the call on every
chromosome. The one exception is chr6's right edge, where the LRR runs 21 Mb past the call (to 101.7 Mb, across the
marker desert).

Bands of 10 Mb on either side of each call edge give a median density ratio, inside/outside, of 0.57.

Density relative to the chromosome mean, in fifths of the distance from the call edge to the centromere:

| position | density / chromosome mean |
|---|---|
| just outside the edge | 2.73 |
| inside, fifth 1 (at the edge) | 1.29 |
| inside, fifth 2 | 0.59 |
| inside, fifth 3 | 0.30 |
| inside, fifth 4 | 0.18 |
| inside, fifth 5 (centromere) | 0.03 |

The Kianian genetic map gives the same picture: median 0.26 cM/Mb inside the call vs 1.07 outside (ratio about 0.24).
The calls hold 35–62% of the cM on every chromosome but chr6 (8%).

## Reading

Crossovers are clearly depleted in the maize calls, at about 1/5 of the outside density. But the calls are very wide,
77% of each chromosome, and they still hold about 36% of all crossovers.

Density falls in steps:
- About 2-fold at the call edge.
- Then steadily across the call, from about the chromosome mean in its outer fifth to near zero at the centromere.

The strongly suppressed core is about 37 Mb, roughly a quarter of the call, and sits around the centromere. So in
maize the v2 call is the repeat-rich, gene-poor domain. Its outer half still recombines at moderate rates, and it is
much wider than the crossover-suppressed pericentromere, which matches the classic "recombination concentrated at
chromosome ends" pattern of maize. Both independent populations, Syn10 DH and the Kianian backcrosses, agree.

Caveats:
- On chr6, the call and its surroundings are poorly sampled because of B73 v2 vs Mo17 structural differences.
- Positions are at 25 kb to 1 Mb resolution.
