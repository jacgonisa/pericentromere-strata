# Rice (osativa, T2T-NIP AGIS1.0): crossovers vs the v2 pericentromere calls

Built by `code/recombination/recomb_prep_osativa.py`, then `code/recombination/recomb_profile.py osativa` (2026-12-10).

## Source
- Chen M, Hua H, Yin C, Li H, Wang Z, Huang X, Qiu J, Wei X (2026) *New Phytol* 251:2295-2299,
  doi:10.1111/nph.71271. Rice NAM: 16 founders crossed to a common parent (Huanghuazhan, per our survey).
- figshare doi:10.6084/m9.figshare.31881931, `recombination_samples.txt` (md5 439a2c6917d2c0412072c1dec6c2a328).
  The paper itself returns 403 to automated access, so what the file holds was worked out from the data, not the
  methods text:
  - Each row is one **distinct** position (510,259 rows), followed by one or more line names. Rows are ragged: 1,912
    rows name 2 to 10 lines. That gives **512,454 crossovers in 16,019 lines** (16 families, N1-N15 and Nx).
  - **Coordinates are IRGSP-1.0.** The largest position per chromosome sits just under the IRGSP-1.0 length
    (chr1 43.245 vs 43.271 Mb). Not stated in the deposit.
  - **Each position is one bp breakpoint estimate** (a parental-genotype switch in one line). I checked line
    N1-10-10D against the deposited 100-kb bin matrix `final_N1.bin.list.map`: each of its chr1 positions falls in
    the 100-kb bin where its A/B/H genotype changes. That includes switches into and out of residual heterozygous
    segments. The breakpoint resolution is not given, so each crossover is a point (start = end).
  - **Population:** homozygous lines, i.e. RILs. Residual heterozygosity in the N1 matrix is 2.8% of calls, about F6.
    I assumed **2 meioses per line** (a selfed RIL carries about twice the single-meiosis map), so
    `# meioses=32038`. Check: lines average 32.0 crossovers, and the resulting map is **1,533 cM** (genome mean
    3.97 cM/Mb). That matches the ~1,500-cM rice map, so the cM/Mb scale is about right.

## Lift: IRGSP-1.0 to T2T-NIP
`recomb_lift.py`, run on each distinct position: +-250 bp flanks, MAPQ >= 30, hit required on the same chromosome,
6 threads. Old assembly: Ensembl Plants IRGSP-1.0 dna_sm, already at `scratch/osativa/ref_genome.fa`.
- 489,613 / 510,259 distinct positions placed (**96.0%**). 38 landed on another chromosome. 6 more were dropped as
  off-diagonal: their offset was more than 0.5 Mb from the median of their 50 nearest placed neighbours.
- **Crossovers placed: 491,066 / 512,454 (95.8%).** All of these are used.

### Lift-bias check
- **Unplaced positions are spread evenly.** Each unplaced position got a T2T coordinate by interpolating between
  placed neighbours. Placement rate is **95.4% inside the v2 call vs 95.9% outside** (`lift_bias.tsv`; per
  chromosome in `lift_bias_chrom.tsv`, 89.6-98.2%, no consistent in/out direction).
- **The share of crossovers inside the call barely moves:** 21.30% before the lift, 21.21% after. Losing positions
  in repeats does not fake suppression.
- **Some of our sequence has no IRGSP-1.0 counterpart, so it can carry no crossovers in these data.** I lifted a
  20-kb grid of T2T-NIP positions back to IRGSP-1.0: 90.0% placed inside the calls vs 93.1% outside
  (`grid_irgsp_cover_chrom.tsv`). The deficit is largest on chr11 (80% inside). Chr9 has its gap outside the call
  (71% outside, the NOR/rDNA arm). The ~3% difference is far too small to explain the 2.6-fold lower density inside
  the calls.

## Results (`compare_chrom.tsv`, medians over 12 chromosomes)

| | value |
|---|---|
| call share of chromosome length | 0.41 |
| call share of crossovers | 0.22 |
| density inside / outside the call | **0.39** (range 0.18, chr11, to 0.81, chr9) |
| low-recombination region (LRR: < 0.25 x chromosome mean, smoothed 5 windows) | **2.7 Mb** (0.5-5.3) |
| v2 call length | **12.8 Mb** |
| Jaccard(LRR, call) | 0.21 |
| LRR edge minus call edge | LRR narrower on every chromosome, by 1.7-8.2 Mb per side |

**Density by zone** (cM/Mb, median over chromosomes): outside the call 5.3, call minus LRR 2.5, LRR 0.29.

**Density against distance from the call edge** (median over 22 edges, relative to the chromosome mean; + = inside):

| Mb from edge | -3..-2 | -2..-1 | -1..0 | 0..+1 | +1..+2 | +2..+3 | +3..+4 | +4..+5 | +5..+6 |
|---|---|---|---|---|---|---|---|---|---|
| density | 1.32 | 1.33 | 1.17 | 0.75 | 0.73 | 0.55 | 0.55 | 0.29 | 0.13 |

## Reading
- **There is a real step at the call boundary.** Crossover density drops by about 40% across the edge, from
  ~1.2-1.3x the chromosome mean just outside to ~0.75x just inside.
- **Inside the call, density keeps falling towards the centromere rather than staying flat.** True crossover
  suppression (< 0.25x the mean) is confined to a 0.5-5 Mb core around the centromere. That core is about 5x
  narrower than the 12.8-Mb median call.
- **So in rice the v2 call is mostly reduced-recombination pericentromere, not crossover-suppressed.** Taken whole,
  the calls are wider than the suppressed region on every chromosome. They are closest on chr11 and chr5 (Jaccard
  ~0.5, in/out 0.18-0.24).
- **Chr9 is the exception: its call shows almost no crossover deficit** (in/out 0.81, LRR only 1 Mb). Chr1 and chr3
  (in/out ~0.56) and chr12 (LRR 0.5 Mb against a 14.6-Mb call) also have calls much wider than any low-recombination
  zone.
- Caveat: these are 16 indica/japonica-type crosses to one parent, with residual heterozygosity. Breakpoint
  resolution is unknown but finer than 100 kb, the profile window size.

## Files
- `events.tsv`: 491,066 point crossovers on T2T-NIP, `# meioses=32038`
- `lift_out.tsv`: every placed distinct position (old chrom/pos, new chrom/pos, MAPQ, strand)
- `lift_bias.tsv`, `lift_bias_chrom.tsv`: placement inside vs outside the call
- `grid_t2t_to_irgsp.tsv`, `grid_irgsp_cover_chrom.tsv`: IRGSP-1.0 coverage of our assembly
- `co_windows.bed`, `co_profile.tsv`, `compare_chrom.tsv`: outputs of `recomb_profile.py`
- Zone and edge tables in this README: `scratch/recomb/helpers_osativa_taestivum/{zones_ricewheat,edge}.py osativa` (edge.py takes a step in Mb and a number of bins: rice 1 6, wheat 5 6 and 20 8)
- Downloaded data: `scratch/recomb/refs/rice_nam/` (14 MB table plus one 15 MB bin matrix used for the check)
