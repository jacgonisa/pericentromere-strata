# A. thaliana (Col-CEN v1.2): crossovers vs the v2 pericentromere calls

Made 2026-12-10 by `code/recombination/recomb_prep_athaliana.py` (download, lift, events), then `code/recombination/recomb_profile.py athaliana`,
then `code/recombination/recomb_prep_athaliana.py --post` (the tables quoted below: `post_summary.tsv`, `edges.tsv`, `edge_profile.tsv`).

## Sources
- **events.tsv**: Lian et al. 2022 Nat Commun 13:3828 (doi:10.1038/s41467-022-31509-8), Supplementary Data 5
  (MOESM8): 13,208 Col x Ler F2 crossovers re-called from the Rowan et al. 2019 reads (E-MTAB-8165), with sample IDs:
  1,576 F2 plants, so `# meioses=3152` (plants without any crossover are not listed: negligible undercount).
  4.2 crossovers per meiosis, 3.1 cM/Mb genome-wide. Coordinates TAIR10.
- **Second check**: Rowan et al. 2019 Genetics 213:771 File S2 (figshare 17431223): 17,077 crossovers, TAIR10, no sample
  IDs. Lifted the same way -> `events_rowan2019.tsv` (17,038 kept); used only for the in/out ratios below.
- **Not available**: Naish et al. 2021 Science (2,080 F2 crossovers mapped on Col-CEN). Not deposited: the PMC
  supplement (PMC10164409) is methods only, table S7 lists read sets, and github.com/schatzlab/Col-CEN has no
  crossover file. Fernandes et al. 2024's own Col-CEN crossover list is not deposited either (code only).
- **Zones**: Fernandes et al. 2024 Genome Biol 25:30, Table S1, Col-0 rows -> `fernandes_zones.bed` (LRZ/NRZ left and
  right, CEN178, plus `LRZ_span` and `NRZ_span` = the whole low- and non-recombining zones).

## Lift (TAIR10 -> Col-CEN v1.2, `code/recombination/recomb_lift.py`, chromosomes 1..5 -> Chr1..Chr5)
| dataset | crossovers in | breakpoint ends placed | crossovers kept (both ends, order kept, width <= 2x + 10 kb) |
|---|---|---|---|
| Lian 2022 F2 | 13,208 | 26,374 / 26,416 (99.8%) | 13,166 (99.7%) |
| Rowan 2019 F2 | 17,077 | 34,114 / 34,154 (99.9%) | 17,038 (99.8%) |

No breakpoint lies in the CEN180 arrays (0 crossovers overlap the Chr1, 2, 3, 5 arrays or the main Chr4 array; 2 lie
in the small Chr4 3.02-3.19 Mb satellite block), as expected.

**Lift-bias check** (`lift_bias.tsv`): the call edges were carried back onto TAIR10 by interpolation between the placed
breakpoints. The placement rate is the same inside and outside the call: 99.3-99.9% of breakpoint ends inside vs
99.8-99.97% outside (both datasets, all chromosomes). The in/out density ratio is lower after the lift (Lian: Chr1 0.94
-> 0.70, Chr2 1.17 -> 0.87, Chr3 0.85 -> 0.64, Chr4 0.47 -> 0.29, Chr5 0.87 -> 0.65). The cause is the 2-3 Mb of
CEN180 sequence that Col-CEN adds inside each call: TAIR10 has gaps or collapsed sequence there, so the TAIR10 call
spans are shorter (Chr1: 6.16 Mb on TAIR10 vs 8.27 Mb on Col-CEN). The lift loses no positions in repeats, so it does
not fake suppression.

## Fernandes zones: build and Jaccard
Table S1 is on the unreleased Col-CEN build t2t-col.20210610, which is in neither the Col-CEN GitHub (v1.2 only) nor
Zenodo 10.5281/zenodo.10429614 (code only). So the zones could not be lifted with `recomb_lift.py`, and the edges are
written as given. Why this is acceptable: the edges are at 100-kb resolution (x00,001). Chromosome lengths differ from
v1.2 by +1.1 to +3.0 kb on Chr1, 3, 4 and 5. Their CEN178 start agrees with our array start within 0.1-2.9 kb on
Chr1-4. Chr5 differs by 15.8 kb, which more likely reflects how the arrays were defined. Chr2 is about 99.6 kb longer
in v1.2, and the difference lies to the right of the CEN178 end, where the ends agree to 37 bp. So only the Chr2
right-hand edges (NRZ 6.4 Mb, LRZ 8.0 Mb) could be off by up to about 0.1 Mb.

| chrom | v2 call (Mb) | Fernandes LRZ | Fernandes NRZ | our LRR | Jaccard call/LRZ | call/NRZ | our LRR/LRZ |
|---|---|---|---|---|---|---|---|
| Chr1 | 11.56-19.83 | 13.20-18.20 | 14.10-17.70 | 13.7-17.8 | 0.61 | 0.44 | 0.82 |
| Chr2 | 0.00-9.79 | 2.40-8.00 | 3.10-6.40 | 3.2-7.3 | 0.57 | 0.34 | 0.73 |
| Chr3 | 10.36-19.46 | 11.80-17.60 | 13.50-16.50 | 12.6-17.0 | 0.64 | 0.33 | 0.76 |
| Chr4 | 1.73-9.10 | 1.50-8.10 | 3.00-7.10 | 1.9-7.6 | 0.84 | 0.56 | 0.86 |
| Chr5 | 8.68-18.48 | 10.60-16.20 | 11.00-14.80 | 11.1-15.9 | 0.57 | 0.39 | 0.86 |

The LRR that `recomb_profile.py` finds in the lifted Lian crossovers agrees with Fernandes's LRZ (Jaccard 0.73-0.86).
Because the two were built independently, this agreement also validates the lift.

## recomb_profile.py (Lian 2022, cM/Mb, 100-kb windows)
Medians over 5 chromosomes: the call is 34.2% of the chromosome and holds 24.3% of the crossovers. In/out density
ratio 0.65. LRR 4.4 Mb vs call 9.09 Mb. Jaccard(LRR, call) 0.49.
Per chromosome (`compare_chrom.tsv`): in/out 0.70, 0.88, 0.64, 0.29, 0.65 for Chr1-5. Rowan 2019 gives the same
(0.69, 0.84, 0.62, 0.32, 0.69). The LRR is narrower than the call on every side: by 2.0-2.6 Mb, except Chr4 right (1.5 Mb)
and Chr4 left (0.2 Mb). Chr2 left is a special case because the call starts at the telomere.

Crossover density across the call edges (`edge_profile.tsv`; median of 9 internal edges, cM/Mb in 1-Mb steps; negative = outside the
call; chromosome mean about 3.1): -3: 3.7 | -2: 3.7 | -1: 5.1 | **+0: 6.1 | +1: 4.2** | +2: 0.3 | +3: 0.0 | +4: 0.0.

## Reading
Crossover density does **not** drop at the call boundary in Arabidopsis. The first 1-2 Mb inside each call are the
crossover-hot pericentromeric flanks, at about 1.5-2x the chromosome mean. Density then falls to about 0 roughly
2 Mb inside the call. So the crossover-suppressed region is the inner part of the call: 4-6 Mb, matching Fernandes's
LRZ, against 7-10 Mb for the call. The call is about 2 Mb wider than the suppressed zone on each side, and it holds
half the crossover density of the arms rather than about none. The exception is Chr4 left. There the call edge
(1.73 Mb) coincides with an abrupt drop to 0.03-0.16 cM/Mb across 1.7-3.7 Mb, which includes the heterochromatic knob region (hk4S, where
Col and Ler also differ by an inversion), so the Chr4 call fits the suppressed region best (Jaccard 0.77 with our LRR, 0.84
with the LRZ). Chr2's call runs from the telomere, through the NOR-proximal arm that still recombines, to 9.8 Mb. It
has the weakest contrast (in/out 0.88).
