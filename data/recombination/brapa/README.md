# *B. rapa* (MIZ1 Mizuna T2T, GCA_052186715.1): crossovers vs the v2 pericentromere calls

Route: `code/recombination/recomb_prep_brapa.py`, then `code/recombination/recomb_profile.py brapa` (2026-12-10).

## Source

**Markelz et al. 2017**, G3 7:2259, doi:10.1534/g3.117.043000.
- Population: R500 (yellow sarson) x IMB211 RILs.
- Genotyping: RNA-seq SNPs (reads SRP022220) on Chiifu v1.5.
- Per-RIL genotypes are public in the authors' repository
  (github.com/rjcmarkelz/brassica_genetic_map_paper, commit fb6d256):
  - `bin-genotypes_ref1.5_v0.1.1.tsv`: 1,527 genotype bins x 124 RILs, with bin start, mid and end on Chiifu v1.5.
  - `Brassica_F8_v2.2_gen.csv`: the final R/qtl map. 1,451 of the bins carry cM; that file also lists 27 extra RILs
    that are not used here.

So crossovers are called per RIL from the genotypes, not by the delta-cM route.
- A crossover interval runs from the lifted end of the left bin to the lifted start of the right bin.
- Each RIL counts as 2 meioses, because selfing to homozygosity accumulates about 2x the breakpoints of one gamete. So
  `# meioses=248` and the density is in cM/Mb on a per-meiosis scale. This assumption only scales the numbers; the
  relative landscape is unaffected.

Old assembly:
- Chiifu v1.5 from BRAD (md5 792476aa…). It matches the bins' extents.
- The Ensembl Brapa_1.0 copy in `scratch/brapa/ref_genome.fa` is **not** v1.5: its A05, A07 and A09 are shorter than
  the bins reach.

A denser *B. rapa* crossover set on Chiifu v3/v4 did not turn up in a quick search. Every public map found is on Chiifu
v1.5 and genic: Markelz 2017, Pelé 2017 (about 200 KASP SNPs per cross), and the RIL resequencing QTL studies.

## Numbers (lift_summary.tsv)

| step | n |
|---|---|
| bins in the final map | 1,451 (124 RILs) |
| bin ends placed at the SNP itself | 2,781 / 2,902 (95.8%) |
| bin ends placed, anchors within ±10 kb | 2,901 / 2,902 |
| bins dropped: lifted ends > 1 Mb apart | 8 |
| bins dropped: cM order disagrees with Mizuna order | 17 |
| bins used | 1,426 |
| crossovers on Chiifu v1.5 (map order) | 2,366 |
| crossovers on Mizuna (events.tsv) | 2,354 |

## Lift-bias check (lift_bias.tsv)

The lift itself is not biased.
- Placement rate: 95.9% inside the call (93/97 bins) and 99.7% outside (1,350/1,354).
- Crossovers kept: 239 vs 234 inside (102%) and 2,115 vs 2,132 outside (99.2%).

**The problem is upstream of the lift.**
- Only **97 of 1,451 bins (6.7%) fall in the v2 calls**, which cover 46% of the genome. The bins are RNA-seq SNPs in
  genes, on a reference (Chiifu v1.5: 257 Mb in chromosomes, 285 Mb with scaffolds) that largely lacks the pericentromeres.
- Six of the ten calls (A03, A05, A06, A08, A09, A10) contain **no bin at all**. On each of A05, A06, A08, A09 and
  A10, the largest gap between markers spans the whole call:

  | chromosome | largest marker gap (Mb) |
  |---|---|
  | A05 | 3.2–43.5 |
  | A06 | 12.8–39.8 |
  | A08 | 0.8–25.2 |
  | A09 | 19.5–54.6 |
  | A10 | 3.1–17.4 |

- On A03, the call (32.9–43.5 Mb, running to the chromosome end) has no marker beyond it. Its crossover density of 0
  there means "no data", not "no crossovers".
- Marker density inside/outside the call is 0.08 on Mizuna.

A whole-genome alignment of Chiifu v1.5 to Mizuna (minimap2 -x asm20; MAPQ >= 5; alignments >= 1 kb; output in
`scratch/recomb/work_brapa/chiifu15_vs_mizuna.paf`) covers **29% of the Mizuna call sequence but 96% of the sequence
outside the calls**. Per chromosome, coverage inside the call ranges from 6% (A09) and 8% (A05) to 61% (A04). Most of
each call has no counterpart in the old reference at all, and the rest is gene-poor, so it carries no RNA-seq SNPs.

## recomb_profile (compare_chrom.tsv; medians over chromosomes)

| metric | median |
|---|---|
| call share of length | 0.462 |
| call share of crossovers | 0.066 |
| density in/out ratio | 0.088 |
| low-recombination region (LRR) | 14.7 Mb |
| v2 call | 18.3 Mb |
| Jaccard LRR vs call | 0.728 |

Density relative to the chromosome mean, in fifths of the distance from the call edge to the centromere:

| position | density / chromosome mean |
|---|---|
| just outside the edge | 0.56 |
| inside, fifth 1 (at the edge) | 0.07 |
| inside, fifths 2–5 | 0.03–0.04 |

Inside the calls these values mostly reflect evenly spread marker-gap intervals.

Per chromosome, the in/out ratio ranges from 0.0 (A03, no data) to 0.36 (A04). The ratio is ≤ 0.03 on A02, A06, A09
and A10.

## Reading

Crossovers that fall between the flanking genic markers of a call are spread evenly over the marker gap. So the
in/out ratio is a valid estimate of the *average* crossover density across the call: few RILs switch parental genotype
across these 15–35 Mb gaps. That average is strongly reduced, with in/out about 0.09 and 7% of crossovers in 46% of
the genome. This is consistent with the calls being crossover-suppressed.

The *shape* inside the call, though, is not resolved, and neither is where the drop occurs relative to the call edge.
- The LRR edges and Jaccard values match the calls on A02, A06, A09 and A10 (Jaccard 0.88–0.98) mainly because the
  call edges coincide with the last genic markers.
- On A05 and A08, the marker gap extends far beyond the call, which dilutes the in-call density. The LRR collapses to
  one window (Jaccard about 0).
- A01, A04 and A07 do have genic markers inside the call. They show intermediate in/out ratios (0.27, 0.36 and 0.19),
  meaning recombination continues in the gene-bearing outer parts of those calls.

A proper edge test for *B. rapa* needs crossovers called against a pericentromere-complete reference (Chiifu v3/v4 or
Mizuna itself), for example by re-calling SRP022220 RNA-seq. That data would still be genic. Better would be pollen or
F2 DNA resequencing.
