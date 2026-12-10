# Brachypodium distachyon: crossovers vs the v2 pericentromere calls (Bd21 T2T, GCA_036872535.1)

**Source.** Woods DP et al. (2017), Plant Physiol 173:269-279, doi:10.1104/pp.16.01178. The data are on Zenodo
(doi:10.5281/zenodo.61660, `Supplemental_dataset_woods_2016.zip`, md5 1bc11e62963fcd0c52c80974db2924f1). The
population is Bd21 x Bd1-1 F7 RILs. The zip holds a genotype matrix (148 rows x 2,664 GBS SNPs; calls Bd21, Bd11,
HET and UNK) and the published map (1,694 markers, 1,456.4 cM). Marker names `Bd<chr>_<pos>` are Bd21 v2.0
positions (NCBI GCA_000005505.2). The supplement's "V2.1" gene coordinates match that assembly exactly. The positions
are rounded to the kb, so each marker is placed to within ±1 kb.

**Route.** `code/recombination/recomb_prep_bdistachyon.py` does the following:
- It lifts the 1,694 map markers from v2.0 to T2T with `recomb_lift.py`.
- It applies the authors' line filters: > 30% missing calls, < 10% or > 90% of one parent, and > 90% identity with
  another line. It also drops all rows of the 3 duplicated IDs.
- It calls crossovers per RIL as switches between homozygous calls along the T2T order. HET and UNK are treated as
  missing, and singleton flips are removed.
- `events_by_line.tsv` keeps the line ID of each crossover.

**Numbers.**

| Step | Result |
|---|---|
| Markers lifted | 1,691 of 1,694 (99.8%) |
| Markers dropped as out of order on T2T | 0 |
| RILs kept | 123 of 143 unique IDs (paper: 124) |
| Singleton flips removed | 126 |
| Crossovers | **3,328**, or 27.1 per RIL |

The meiosis count assumes 2 meioses per RIL: a selfed RIL carries about twice the single-meiosis map. That gives
`# meioses=246` and density in per-meiosis cM/Mb. The implied map is 1,353 cM against the published 1,456 cM, so the
assumption holds. The deficit is double crossovers lost between sparse markers and to the singleton filter.

**Lift-bias check** (`lift_bias.tsv`, `lift_bias_chrom.tsv`, `grid_v2_cover_chrom.tsv`):

| | Inside v2 call | Outside v2 call |
|---|---|---|
| Markers placed | 449 / 450 (99.8%) | 1,242 / 1,244 (99.8%) |
| Marker density before lifting (/Mb) | 3.53 | 8.44 |
| Marker density after lifting (/Mb) | 3.53 | 8.43 |
| 20-kb T2T grid with a v2.0 counterpart | 96.5% | 99.0% |

The lift loses nothing preferentially in the calls. Two things are inherent to the data, not the lift:
- Marker density is lower inside the calls, because GBS markers follow genes.
- 3.5% of the called sequence has no counterpart in v2 (mostly centromeric satellite). It can carry no markers. It
  only widens the crossover intervals that span it.

**recomb_profile medians** (5 chromosomes):

| Measure | Median |
|---|---|
| Call share of chromosome length | 0.49 |
| Call share of crossovers | 0.257 |
| Density inside / outside the call | 0.349 |
| LRR (low-recombination region: < 25% of the chromosome mean) | 5.6 Mb |
| Call length | 26.9 Mb |
| Jaccard (LRR vs call) | 0.21 |

The LRR is narrower than the call on every chromosome. The call edges lie 1.4-20 Mb outside the LRR edges.

**Reading.** Crossover density does drop at the call boundary on every chromosome. In 3-Mb bands either side of the
edges it falls about two-fold, for example 6.1 to 2.8 cM/Mb (chr1 left) and 6.9 to 2.6 (chr2 left). Inside the
calls there are two zones:
- The outer part of the call still recombines at about half the arm rate: 2.9-4.1 cM/Mb against 6.1-8.3 outside.
- The truly crossover-suppressed core (0.1-0.5 cM/Mb) is only 5.6-7.4 Mb around the centromere.

So in Brachypodium the v2 calls are wider than the crossover-suppressed region. They cover the suppressed core plus
a broad flank of reduced but substantial recombination. They are not the cold region itself.

The mismatch is largest on chr1 and chr4, where the call is 38 and 32 Mb (50-64% of the chromosome). It is smallest
on chr2 and chr5, with Jaccard 0.45-0.49. On chr5 the call reaches to 1.2 Mb from the left telomere. Recombination is
high just outside it (16 cM/Mb), but that band is only 1.2 Mb wide.

**Caveats.**
- The data are one cross and 123 RILs, with markers about every 160 kb. Intervals inside the calls are wider
  because markers are sparser there, so density is smoothed over larger distances.
- HET segments count as missing, so a breakpoint inside residual heterozygosity is placed over the whole HET span.
