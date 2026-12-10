# Potato (Desiree hap2 T2T, GCA_049996055.1): crossovers vs the v2 pericentromere calls

Route: `code/recombination/recomb_prep_stuberosum_t2t.py`, then `code/recombination/recomb_profile.py stuberosum_t2t` (2026-12-10).

## Source

The two datasets named in the brief do not publish crossover coordinates.

- **Jiang et al. 2023** (Hortic Res, doi:10.1093/hr/uhad079; 2,163 F2, 41,945 crossovers, DM v6.1). The only
  supplement is `web_material_uhad079.zip`. It holds figures and four summary tables. Table S2 gives counts per
  chromosome for the 3,140 Upotato 1 crossovers. There are no positions. Re-calling them from the reads (PRJNA904517:
  2,164 runs, 8.17 Tbases, 2.90 TB fastq.gz) is far beyond the 25 GB budget. Even Upotato 1 alone (~200 F2) is about
  270 GB of fastq.gz plus alignment: roughly 2,000–4,000 CPU hours for the full set.
- **Marand et al. 2017** (Genome Biol, doi:10.1186/s13059-017-1326-8; DM v4.04). The supplements are PDFs of figures,
  primers and test tables, with no crossover table. Only reads are available (PRJNA356643, PRJNA335820).
- Clot et al. 2024 (Potato Research, 1,536 skim-sequenced diploids, DM v6.1) has only PDF supplements, and its article
  page sits behind a login redirect.

**Used instead:** Endelman & Jansky 2016, Theor Appl Genet 129:935, doi:10.1007/s00122-016-2673-7, ESM 3.
- Population: F2 from DM1-3 x M6 (an S7 inbred of *S. chacoense*), one selfed F1.
- Data: 178 F2 plants x 2,264 SolCAP SNPs, with 0/1/2 genotypes, DM v4.03 position, linkage chromosome and cM.
- Crossovers are called per plant (see the prep script docstring). A dosage step of 2 counts as two crossovers.
  F2 = 2 meioses per plant, so `# meioses=356` and the density is in cM/Mb.
- DM v4.03 is the local Ensembl SolTub_3.0 (`scratch/stuberosum_t2t/ref_genome.fa`). In a check of 60 random SNPs, 51
  have their SolCAP context sequence (Felcher 2012, Table S1) exactly at the stated position.
- This is a different cross (wild-species hybrid) and a different genotype from Desiree, at much lower resolution than
  Jiang: crossover intervals are about 0.1–2 Mb.

## Numbers (lift_summary.tsv)

| step | n |
|---|---|
| SNPs (39 on DM chr0) | 2,264 |
| placed at the SNP itself (any chromosome) | 2,082 (92%) |
| placed on the linkage chromosome, anchors within ±10 kb | 2,163 (95.5%) |
| dropped: cM order disagrees with Desiree order | 38 |
| SNPs used | 2,125 |
| crossovers on DM v4.03 (linkage order, own-chromosome SNPs) | 2,811 |
| crossovers on Desiree hap2 (events.tsv) | 2,677 |

## Lift-bias check (lift_bias.tsv)

Placement rate:
- Inside the v2 call: 97.6% (498/510 SNPs).
- Outside the call: 95.3% (1,627/1,707).

Crossovers kept (Desiree vs DM):
- Inside the call: 326/328 = 99.4%.
- Outside the call: 2,351/2,483 = 94.7%.

The lift does not lose positions preferentially in the calls.

Marker density inside/outside the call:
- Before the lift (on DM v4.03, over the DM extent of the call): 0.29.
- After the lift (on Desiree): 0.23.

The calls carry fewer SNPs per Mb because the SolCAP array is genic. This lowers resolution in the calls, but it does
not bias the crossover counts.

The losses outside the call are almost all on **chr8**. There, 54 of the 106 distal SNPs (DM v4.03 chr08 above about
44 Mb) do not align to Desiree hap2. Desiree's chr8 is 48.1 Mb against DM v4.03's 56.9 Mb. As a result, 104 of 205
outside-call crossovers on chr8 are lost. This depresses the outside density on chr8, so it errs against the result.

## recomb_profile (compare_chrom.tsv; medians over chromosomes)

| metric | median |
|---|---|
| call share of length | 0.597 |
| call share of crossovers | 0.098 |
| density in/out ratio | 0.078 |
| low-recombination region (LRR) | 25.9 Mb |
| v2 call (chr 4–12) | 35.2 Mb |
| Jaccard LRR vs call | 0.761 |

Per chromosome, the in/out ratio is 0.035–0.215. The LRR lies inside the call on every chromosome with a CENH3
centromere (chr4–12), by these margins:
- Left edge: 1.2–7.8 Mb inside the call.
- Right edge: 1.0–15.7 Mb inside the call (chr10 is the 15.7 Mb case).

Density relative to the chromosome mean, in fifths of the distance from the call edge to the centromere
(chr4–12):

| position | density / chromosome mean |
|---|---|
| just outside the edge | 1.27 |
| inside, fifth 1 (at the edge) | 0.62 |
| inside, fifth 2 | 0.07 |
| inside, fifths 3–5 | 0 |

Bands of 3 Mb on either side of each call edge (scratch/recomb/work_common/edges.py) have a median density ratio,
inside/outside, of 0.47.

## Reading

Crossovers are strongly depleted in the v2 calls. The calls hold about 60% of the sequence but only about 10% of the
crossovers, and the density in the calls is about 1/13 of that outside. So the calls coincide with the
crossover-suppressed pericentromere, not just with heterochromatin flanking the centromere.

The density already drops at the call boundary, by about a factor of 2 within 3 Mb. But the strongly suppressed core
(below 25% of the chromosome mean) is somewhat narrower than the call, typically by 2–4 Mb per side, so each call edge
includes a transition zone of intermediate recombination.

Exceptions:
- chr1, chr3 and chr6 have the highest in/out ratios (about 0.2). chr1 and chr3 have no CENH3 centromere, so no LRR is
  computed for them.
- chr12's right edge (50.7 Mb) has more crossovers just inside the call than just outside.
- chr1's first 5.7 Mb (outside the call) is crossover-poor.

At ~1–2 Mb marker spacing in the calls, the edge positions are uncertain by roughly ±1–2 Mb.
