# C. reinhardtii: tetrad crossovers vs the v2 pericentromere calls (CC-4532 v6.0)

Prepared 2026-12-10 for the recombination check of the pericentromere calls. Script:
`code/recombination/recomb_prep_creinhardtii.py`, then `code/recombination/recomb_profile.py creinhardtii`, then the script again with `--post`.

## Source
- Liu H et al. (2018) *Nat Ecol Evol* 2:164-173, doi:10.1038/s41559-017-0372-7. Whole-genome-sequenced full tetrads: 27 tetrads
  (108 spores) from 3 crosses. CC-124 x CC-1010: 6 tetrads (sparse markers, median breakpoint interval 726 kb).
  CC-2935 x CC-2936: 12 tetrads (median 1.5 kb). CC-408 x CC-2936: 9 tetrads (median 13 kb).
- Events table: `All.events.June.2021.xlsx`, sheet `algae.co` (gattaca.nju.edu.cn), 611 COs on JGI v5 (v5.5 release).
  Each CO is listed once with its two reciprocal spores. The interval used is the union of the two spores' flanking
  markers. Each tetrad is one meiosis, so `# meioses=27` and the weights are 1.
- Old assembly: NCBI GCA_000002595.3 "Chlamydomonas_reinhardtii_v5.5", renamed to `chromosome_N`.

## Numbers
| step | n |
|---|---|
| COs in | 611 (27 tetrads) |
| both flanks placed on the expected v6 chromosome, width <= 2x v5 + 50 kb (**used**) | **494** (80.9%); 18.3 per meiosis (range 11-30) |
| dropped: flanks too far apart in v6 | 53 |
| dropped: flanks on different v6 chromosomes | 17 |
| dropped: both flanks on an unexpected v6 chromosome | 19 |
| dropped: one / both flanks unplaced | 25 / 3 |
| ends reversed (inverted v5 block), swapped and kept | 20 |

Flank lift: 1,191 of 1,222 flanks placed (97.5%). A v5 2-kb grid placed 90.6% (`lift.log`).

**v5 misassemblies:** 70 of the 117 dropped COs sit at just 12 v5 loci, each recurring in 3 or more tetrads (`dropped.tsv`).
Examples: chr11:2.19-2.38 Mb in 7 tetrads; chr5:0.71-0.73 Mb; chr2:6.97 Mb; and chr9 -> v6 chr02. These are genotype
switches at v5 misjoins, not meiotic COs, so dropping them is correct. None of the 17 "different chromosome" COs is a
singleton. Among the kept COs, 3 short intervals in the CC-2935 x CC-2936 cross recur in 3 tetrads:
chr01:3.75 Mb, chr01:6.52 Mb and chr11:4.14 Mb. They may be hotspots or residual artefacts. I left them in.

## Lift-bias check (`lift_bias.tsv`)
Each v6 call edge was carried back to v5 through the nearest lifted grid point (medians over 17 chromosomes):
- **Flanks inside the call are not lost preferentially.** The placement rate of CO flanks is 1.00 inside the call and
  1.00 outside.
- **The CO deficit is already in the v5 data.** The flank density inside/outside the call is 0.34 on v5 (before
  lifting) and 0.20 on v6 (after).
- **About half of each call has no v5 counterpart.** v6 coverage by lifted v5 grid points is **0.52 inside the calls
  vs 0.91 outside**. v5 collapsed or missed much of this repeat sequence, so no markers (and no CO calls) could sit
  inside it. COs whose flanking markers span such a gap are still spread across it.
- **Two chromosomes have no usable v5 counterpart.** chromosome_11 (call covered 0.009 by v5 chr11) and chromosome_15
  (0.12; v5 chr15 is only 1.9 Mb against 5.9 Mb in v6). Their zero-CO calls are uninformative. Their back-mapped v5
  coordinates are also unreliable (chr11's lands on the 2.19-2.38 Mb misjoin).

## recomb_profile medians (`compare_chrom.tsv`, 17 chromosomes)
- call_share_len 0.054, call_share_co 0.000, in_out_ratio 0.003.
- LRR 0.44 Mb vs call 0.42 Mb; Jaccard(LRR, call) 0.072.
- The 0.003 ratio is exaggerated: the calls are small (0.2-0.4 Mb on most chromosomes), and under a uniform rate they
  should hold only 1-3 COs each.

Pooled counts (`edges.tsv`; CO midpoints):

| calls | observed | expected (by length) | obs/exp | Poisson P(X <= obs) |
|---|---|---|---|---|
| all 17 | 19 | 50.9 | 0.37 | 3e-7 |
| without chr11 and chr15 | 19 | 42.4 | 0.45 | 5e-5 |
| 10 calls that contain the centromere (without chr11, chr15) | 15 | 30.3 | 0.50 | 0.002 |
| the same without chr13 | 5 | 14.0 | 0.36 | |

At the call edges (medians), the rate is 15.8 / 18.9 cM/Mb in the 1 Mb outside the left / right edge. It falls to
1.5 / 0 cM/Mb in the 0.25 Mb just inside. The chromosome mean is 16.2 cM/Mb.

## Reading
- **Crossovers drop sharply at the edges of the centromere-containing calls.** Within 0.25 Mb inside the edge the rate
  is near 0 against ~16-19 cM/Mb outside, and 12 of the 17 calls hold no CO at all. Pooled over the centromere calls,
  COs are at 0.4-0.5x the length expectation.
- **Where a call contains the centromere, the low-recombination region is as wide as the call or wider.** The LRR is
  wider by 0.1-0.9 Mb on chromosome_03, _07 and _17, and similar on _01, _05 and _10. So the call is the core of the
  CO-suppressed zone rather than a heterochromatic flank around it.
- **Calls away from the centromere behave differently.** On chromosome_02, _06, _09 and _14 the call sits at a
  chromosome start, and on chromosome_08 it sits mid-arm, 1.7 Mb from the centromere at the chromosome end. These show
  modest CO deficits (chr02 2 vs 3.1 expected; chr08 normal at 25 cM/Mb).
- **chromosome_13 and chromosome_15 have large calls (3.0 and 3.5 Mb).** chr13 keeps 0.6x the expected COs. chr15
  cannot be judged on v5-derived data.
- **Caveats:** there are only 27 meioses, CC-124 x CC-1010 breakpoints are ~0.7 Mb wide, and half the call sequence
  is absent from v5. Re-calling the COs on v6 from the raw reads (PRJNA373800 / PRJNA374752) would remove the last
  two limits.
