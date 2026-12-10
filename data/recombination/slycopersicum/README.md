# S. lycopersicum (SL3.0 Heinz 1706): crossovers vs the v2 pericentromere calls

Made 2026-12-10 by `code/recombination/recomb_prep_slycopersicum.py` (download, lift, events), then `--maps` (Sim 2012 genetic maps),
then `code/recombination/recomb_profile.py slycopersicum`, then `--post` (writes `post_summary.tsv`, `edges.tsv` and `edge_profile.tsv`).

## Source
- **events.tsv**: Fuentes et al. 2024 PLoS Genet 20:e1011336 (doi:10.1371/journal.pgen.1011336), S2 Table: 6,382
  crossovers from pooled-pollen (gamete) sequencing of five F1 hybrids of S. lycopersicum with S. pimpinellifolium,
  S. chmielewskii, S. neorickii, S. habrochaites and S. pennellii. Coordinates are SL4.0. All five hybrids are pooled,
  weight 1 each (`events_by_hybrid.tsv` keeps the hybrid label).
  **Denominator**: a pollen pool gives no per-meiosis count, so events.tsv has no `# meioses` line, and densities are
  crossovers per Mb. Only the relative landscape (inside vs outside, edges) is interpretable.
- Caveat: these are interspecific hybrids. Divergence and structural variants (for example the S. pennellii and
  S. habrochaites inversions) suppress crossovers on their own. The closest cross (S. pimpinellifolium) is reported
  separately below.

## Lift (SL4.0 -> SL3.0, `code/recombination/recomb_lift.py`, SL4.0chNN -> NN)
Breakpoint ends: 12,764 in, 12,668 placed (99.2%). 91 failed on MAPQ or coverage, and 15 landed on another chromosome
(dropped). Crossovers: 6,382 in, 6,304 with both ends placed, 6,303 kept (98.8%). Five intervals whose ends came out
reversed on the minus strand (reoriented SL3.0 blocks) were swapped and kept, and one other reversed interval was
dropped. By hybrid, crossovers in/kept: Chmielewskii 1,618/1,597, Habrochaites 832/821, Neorickii 1,700/1,691,
Pennellii 1,192/1,175, Pimpinellifolium 1,040/1,019.

**Lift-bias check** (`lift_bias.tsv`; call edges carried back onto SL4.0 from the nearest placed breakpoint): the
placement rate inside the call is 94.4-100% (60-200 ends per chromosome) and outside it is 98.3-99.9%. The in/out
density ratio is unchanged by the lift: SL4.0 vs SL3.0 per chromosome 0.060/0.055, 0.047/0.044, 0.044/0.049,
0.033/0.035, 0.037/0.035, 0.081/0.072, 0.039/0.039, 0.045/0.044, 0.038/0.036, 0.038/0.038, 0.026/0.024, 0.036/0.036.
The few ends lost inside calls cannot account for a roughly 25-fold contrast.

## recomb_profile.py (crossovers per Mb, 200-kb windows)
Medians over 12 chromosomes: the call is 76.7% of the chromosome and holds 12.1% of the crossovers. In/out density
ratio 0.039 (0.024-0.072 per chromosome). Inside the calls the density is about 1 crossover/Mb; outside it is
16-40/Mb.
With the default smoothing (5 windows = 1 Mb), the LRR is 9.2 Mb and Jaccard(LRR, call) is 0.19. Inside the call
there are about 1 crossover per Mb, against a threshold of 0.25 x mean, about 2/Mb, so 1-Mb smoothing lets Poisson
noise break the LRR run early. A sensitivity run with `--smooth 25` (5 Mb; saved as `compare_chrom_smooth25.tsv`;
the other outputs are the default run) gives an LRR of 33.3 Mb and a Jaccard of 0.73. Its edges are within 2-6 Mb of
the call edges on chromosomes 4, 5, 6, 11 and 12.

Density across the call edges (`edge_profile.tsv`; median of 23 internal edges, crossovers/Mb in 2-Mb steps; negative = outside;
chromosome mean about 7.8): -6: 31.7 | -4: 30.8 | -2: 19.5 | **+0: 3.0** | +2: 1.5 | +4: 1.0 | +6: 0.5.

## Second check: SolCAP genetic maps (Sim et al. 2012 PLoS One 7:e40563)
SolCAP SNPs were placed directly on SL3.0 from their Table S1 flanking sequences: 8,709 of 8,784.
| map | cross (F2) | markers | placed on map chromosome | order conflicts dropped | used | median in/out cM/Mb |
|---|---|---|---|---|---|---|
| EXPIM 2012 | Moneymaker x S. pimpinellifolium LA0121 | 4,491 | 4,447 | 6 | 4,441 | 0.019 |
| EXPEN 2012 | Moneymaker x S. pennellii LA0716 | 3,687 | 3,648 | 11 | 3,637 | 0.026 |

Outputs: `genetic_map_expim2012.tsv` and `genetic_map_expen2012.tsv` (events format, `# meioses=1`, so cM/Mb). The
calls hold 0.3-10.4 cM of the 67-128 cM per chromosome (EXPIM), so the maps agree with the pollen data. The SolCAP
SNPs are genic, so markers are sparse inside the gene-poor calls. That does not bias the cM sums: an interval that
spans a call contributes its delta cM in proportion to its overlap with the call.

## Reading
Tomato is the clear case. Crossover density drops roughly 10-fold right at the call boundary, from about 20-30/Mb
in the 4 Mb outside to about 3/Mb in the first 2 Mb inside, and stays near 1/Mb across the call, which is 25 times
lower than outside. So the v2 call is the crossover-suppressed pericentromere, not only a heterochromatic flank. This
holds in all five hybrids: in/out medians are 0.022-0.046, and 0.118 for S. pimpinellifolium, the closest relative,
whose weaker contrast is still about 8-fold. It also holds in two independent F2 genetic maps (0.019 and 0.026).
Exceptions: on **chromosome 3** the suppressed region is wider than the call. No crossover from any hybrid falls
between 8.5 Mb and the call's left edge at 18.3 Mb, and 2-6 Mb outside the right edge is also nearly crossover-free.
The SL3.0 chr3 left pericentromere is about 5 Mb longer than in SL4.0, where the call edge lands at 13.0 Mb. On chr2
right the drop starts about 2 Mb outside the call. On **chromosome 1** the LRR (98.2-98.46 Mb) and its Jaccard of 0 are
artifacts of `config/centromeres/slycopersicum.tsv`, which places the chr1 centromere at 98.0-98.46 Mb, the end of the
chromosome. Crossovers alone place the chr1 suppressed region inside the call (3.9-76.4 Mb, in/out 0.055).
