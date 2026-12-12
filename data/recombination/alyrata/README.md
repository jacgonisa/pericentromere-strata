# Arabidopsis lyrata (MN47 long-read assembly): crossovers vs the pericentromere calls

**Status: finished (2026-12-12).** The route is `code/recombination/recomb_prep_alyrata.py`, then `code/recombination/recomb_spans.py alyrata`,
then `code/recombination/recomb_profile.py alyrata`.

## Source

Hämälä T, Mattila TM, Leinonen PH, Kuittinen H, Savolainen O (2017), Mol Ecol 26:3484, doi:10.1111/mec.14135. Dryad
doi:10.5061/dryad.q713h (CC0). Dryad refuses scripted downloads, so the files are fetched by hand. In the working tree they are
in `scratch/recomb/refs/alyrata_hamala/`:
- `Family1.csv` and `Family2.csv`, in R/qtl CSV format separated by ";".
- `QTL_script.r`.

**Population.** Two F2 families, Karhumäki (Russia, ssp. *petraea*) x Mayodan (North Carolina, ssp. *lyrata*).

**File layout.**
- Rows 1-3 give the marker name, linkage group and JoinMap cM.
- The remaining rows hold the plants, with genotypes K / H / M, and `-` for missing.
- Marker names follow the pattern `c<chrom>p<Mb>`, which is the ddRAD SNP position on *A. lyrata* v1.0 (Hu et al.
  2011). v1.0 is the same accession (MN47) as our assembly.

**Plant filter.** As in the authors' script, plants with 100 or fewer typed markers are left out. That leaves 146 and 153
F2, which at 2 meioses each gives 598 meioses.

## Processing

1. **Lift.** SNPs are lifted from v1.0 (`scratch/alyrata/ref_old.fa`) with `recomb_lift.py`, using anchors at 0, ±1,
   ±2 and ±5 kb. 3,310 of 3,314 SNPs are placed. Linkage group N lands on scaffold_N for all 8 groups.
2. **Marker order.** Physical order and JoinMap order agree, with Spearman 0.98-1.0 per group. JoinMap does shuffle
   tightly linked markers, though: a strict non-decreasing-cM filter would drop half of the SNPs. Only markers more than
   10 cM from the median of their 10 physical neighbours are dropped, which removes 16.
3. **Why raw switches cannot be used.** Raw genotype switches, with singleton flips removed (the potato route), give 13.4
   crossovers per meiosis. The published maps are 698 and 700 cM, about 7 per meiosis. 26% of neighbouring crossovers
   lie within 0.5 Mb of each other, and 8 plants carry 55-114 crossovers. Both are ddRAD genotype errors.
4. **HMM.** An F2 hidden Markov model is run per plant and linkage group:
   - states K/H/M, Viterbi path;
   - Haldane transitions from the physical distance times the group's mean cM/bp;
   - genotype error 0.10.

   Markers that disagree with the path in more than 15% of plants (85 SNPs) are dropped, and the path is recomputed.
   A change of state is a crossover; a change K<->M counts as two.
5. **Result.** 4,006 crossovers, 6.69 and 6.71 per meiosis in the two families. Sweeping the error rate over 0.03-0.10,
   with or without requiring 3-5 calls per segment, gives 5.7-10.8 per meiosis. The share of crossovers inside the calls
   stays at 0.43-0.48 throughout.
6. **Span.** 8/8 chromosomes; the span covers 97.2% of the genome.
7. **Lift bias** (`lift_bias.tsv`). SNPs are used at 96.3% inside the calls and 97.1% outside. Crossovers called on v1.0
   in physical order, placed by interpolation, give a similar inside share.

## Results (compare_chrom.tsv, summary.tsv)

- **Overall depletion.** The calls cover 56% of the chromosomes and hold 47% of the crossovers. The in/out ratio is 0.70
  pooled and 0.69 as a median over chromosomes (range 0.46-1.03), close to *A. thaliana* (0.64).
- **Calls reach chromosome ends.** On 5 of the 8 chromosomes the call runs to a chromosome end: scaffold_1, 4, 5, 7 and
  8. On those chromosomes the call includes crossover-rich arm sequence. On scaffold_1 and scaffold_4 crossovers are not
  depleted at all (ratio 1.03 and 1.01).
- **Small crossover-cold core.** The core around the centromere spans a median of 1.1 Mb, against a 14.7-Mb call, so the
  cold/call ratio is 0.08. It lies inside the call on 8/8 chromosomes. The core is likely underestimated: crossover
  intervals that span the satellite arrays have their weight spread over the gap.
- **Interpretation.** The genomic call in *A. lyrata* is mostly the band where crossovers are reduced but present, not
  the cold core.
