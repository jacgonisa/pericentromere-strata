# M. polymorpha: LD-based recombination-rate map vs the v2 pericentromere calls (MpTak1 v7.1)

Prepared 2026-12-10 for the recombination check of the pericentromere calls. Script:
`code/recombination/recomb_prep_mpolymorpha.py`, then `code/recombination/recomb_profile.py mpolymorpha`, then the script again with `--post`.

**This is a population (historical) recombination rate estimated from linkage disequilibrium (ReLERNN), not counted
meiotic crossovers.** It shows where recombination has happened over the population's history, averaged over ~22-kb
windows. It gives no meiosis count, and its absolute scale depends on ReLERNN's assumptions. There is therefore no
events.tsv, only `rate.bed`, in cM/Mb (per-bp rate x 1e8).

## Source
- Beaulieu C et al. (2025) *Nat Genet* 57:729-740, doi:10.1038/s41588-024-02071-4. ReLERNN map from 104
  ssp. *ruderalis* accessions: https://marchantia.info/variants/data/bigwig/recomb_rate_ReLERNN.bw, on MpTak v6.1.
- Old assembly: MpTak_v6.1.genome.fasta (marchantia.info). chrN corresponds 1:1 to v7.1 N; I checked this with a
  200-kb probe lift, where 980 of 982 placed points landed on the same-numbered chromosome.
- Sex chromosomes (chrU, chrV) and unplaced scaffolds were left out (131 windows).

## Numbers (`lift_summary.tsv`, `lift.log`)
| step | n |
|---|---|
| windows on chr1-8 | 10,725 |
| window ends placed (MAPQ >= 30, same chromosome) | 20,408 of 21,450 (95.1%) |
| windows kept (both ends placed, width 0.5-2x the original) | **9,531 (88.9%)** |
| dropped: an end unplaced / width changed | 915 / 279 |
| inverted blocks (ends swapped) | 108 |

## Lift-bias check (`lift_bias.tsv`)
Each v7.1 call edge was carried back to v6.1 through a lifted 2-kb grid (94.6% placed). Medians over 8 chromosomes:
- **Fewer windows survive the lift inside the calls.** Windows kept: 0.73 inside the calls vs 0.90 outside. Grid
  placement: 0.85 vs 0.95.
- **About half of each v7.1 call has no v6.1 counterpart.** Coverage of the v7.1 calls by lifted v6.1 sequence is
  0.54 inside vs 0.87 outside: v7.1 contains repeat sequence missing from v6.1. Those parts of the calls have no rate
  value; they are NaN in the windows and left out of the means.
- **The lift does not change the inside/outside contrast.** The mean rate ratio inside/outside the call is 0.94 on
  v6.1 with all windows, 0.92 on v6.1 with kept windows only, and 0.92 on v7.1.

## recomb_profile medians (`compare_chrom.tsv`, 8 chromosomes)
- call_share_len 0.080, call_share_co 0.070, **in_out_ratio 0.898**.
- LRR 0.10 Mb vs call 2.19 Mb; Jaccard 0.000.
- At FRAC = 0.25 the LRR is a single 0.1-Mb window at the centromere on 7 of 8 chromosomes. The map has no broad
  recombination desert.

Per chromosome (`edges.tsv`, cM/Mb):

| chr | call (Mb) | centromere (Mb) | in call | chromosome mean | +-0.5 Mb around the centromere |
|---|---|---|---|---|---|
| 1 | 30.81-31.85 | 14.70 | 0.133 | 0.151 | 0.072 |
| 2 | 17.71-31.40 | 15.16 | 0.180 | 0.149 | 0.111 |
| 3 | 19.69-28.14 | 19.21 | 0.113 | 0.122 | 0.107 |
| 4 | 24.49-26.30 | 15.67 | 0.235 | 0.137 | 0.054 |
| 5 | 1.58-2.62 | 12.89 | **0.008** | 0.145 | 0.088 |
| 6 | 20.33-23.79 | 12.10 | 0.155 | 0.167 | 0.122 |
| 7 | 3.76-4.98 | 12.95 | 0.090 | 0.163 | 0.152 |
| 8 | 4.58-7.14 | 10.87 | 0.195 | 0.151 | 0.072 |

Folded TEL(0) -> CEN(1) profile, in deciles: 0.11, 0.15, 0.16, 0.18, 0.17, 0.15, 0.15, 0.15, 0.14, 0.12.

## Reading
- **No v2 call contains the centromere.** The calls sit 0.5-16 Mb away from the centromeres in this config. So this
  dataset tests "repeat-rich call vs recombination" on the arms, not a pericentromere around the centromere.
- **Inside the calls the population rate is close to the chromosome average.** The median ratio is 0.90, and the rate
  is higher than average on chr2, chr4 and chr8. There is no drop at the call edges. The exceptions are chr5 (call at
  1.6-2.6 Mb: rate 0.008, ~5% of the mean, a sharp recombination-cold block) and chr7 (0.55x).
- **Recombination near the centromeres is only mildly reduced.** Within 0.5 Mb of the centromeres it is ~0.6x the
  chromosome mean (median 0.09 vs 0.15), and the reduced region is narrow (<= 0.1-0.3 Mb at the 0.25x threshold).
- **ReLERNN smooths and is population-averaged.** It recovers broad deserts poorly near repeats, where SNP calls are
  sparse and v6.1 lacks sequence, so a narrow meiotic suppression could be blurred.

## Second check: Diop et al. 2020 ddRAD genetic map (not used)
Diop SI et al. (2020) *Plant J* 101:1378-1396, doi:10.1111/tpj.14638. The figshare record 10.6084/m9.figshare.7803626
holds only the linkage-group-ordered assembly (FASTA, GFF3, a chain file from v3.1 scaffolds) and the ddRAD barcodes.
It has **no marker table with cM**. The marker map would be in the Wiley Supporting Information. I did not try it, because Wiley returned 403 to
every automated request for Plant J pages in this session. So it is not cheap. Rebuilding it would mean re-genotyping the ddRAD reads (ENA ERR3184756, ERR3184777-783;
8 runs) on v7.1. I did not start that.
