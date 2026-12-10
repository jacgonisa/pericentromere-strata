# P. patens: crossovers vs the v2 pericentromere calls (Phypa V3)

Prepared 2026-12-10 for the recombination check of the pericentromere calls. Script: `code/recombination/recomb_prep_ppatens.py`,
then `code/recombination/recomb_profile.py ppatens`, then the script again with `--post`.

## The intended dataset (Lang et al. 2018) is blocked
Lang D et al. (2018) *Plant J* 93:515-533, doi:10.1111/tpj.13801 has the GoldenGate map: 539 Gd x Vx progeny and
4,220 mapped SNPs, built on V1.2 and used to build V3. Its per-SNP table (File S3, "JGI bead array SNP QC") exists
only in the Wiley Supporting Information. I could not get it:
- onlinelibrary.wiley.com returns HTTP 403 for both the article page and `action/downloadSupplement`.
- The paper is not in PMC or Europe PMC (`hasSuppl = N`).
- The accepted manuscripts on OSTI, White Rose, eScholarship, HAL and UNIGE carry no supplements.
- The CoGe genome (gid 33928) has Vx/Re/Ka-vs-Gd SNP VCFs but no genetic-map or bead-array track.
- Stevenson et al. 2016 (*Plant Cell*, same array) lists chromosome-12 markers only.
- Searches of figshare, Zenodo and Dryad found nothing.

**To finish the intended analysis**, someone with browser access should download File S3 from the Wiley page, or ask
the authors (D. Lang / S. Rensing / A. Cuming) for the marker table with cM, V3 positions and genotypes.

## Fallback used: Kamisugi et al. 2008 per-line genotypes
- Kamisugi Y et al. (2008) *Plant J* 56:855-866, doi:10.1111/j.1365-313X.2008.03637.x, PMC2667646. Supplements came
  from the Europe PMC supplementaryFiles API.
- **Population:** 188 haploid F1 gametophyte lines from Gransden 2004 x Villersexel K3. Each line is one meiosis, so
  `# meioses=188`.
- **Genotypes:** Appendix S2, 1,322 markers (AFLP and SSR), parsed from the PDF.
- **Anchoring to V3 (sequence placement, not a lift between versions):**
  - AFLP: SCALPHunter candidate fragments (Appendix S1) aligned with minimap2 -x sr. A placement needs MAPQ >= 30 and
    >= 80% of the fragment aligned.
  - SSR: placed by exact primer-pair matching (Table S1); the product must be unique and 50-2,000 bp.

| step | n |
|---|---|
| AFLP candidate sequences / placed | 253 / 235 (92.9%) |
| AFLP markers with a candidate and genotypes / placed consistently | 217 / 192 |
| SSR markers with primers and genotypes / placed | 38 / 30 |
| markers anchored | 222 |
| dropped as out of order or misplaced (singleton share > 0.20 against physical neighbours; `markers_dropped.tsv`) | 28 |
| **markers used** | **194, on 22 of 27 chromosomes** (none on 12, 18, 24, 26, 27) |
| crossovers called (switches between consecutive non-missing markers, singleton flips set to missing) | **2,820** = 1,500 cM over the marker spans |

Lang et al.'s full map is 5,433 cM. Ours is shorter because the marker spans cover only part of each chromosome.

**Check that each chromosome's markers come from one linkage group:** on 15 of 22 chromosomes all used markers come
from a single 2008 linkage group. The other 7 combine 2-3 groups that were split in the 2008 map. Two 2008 groups also reach a second chromosome: LG1 on chr17 (3 markers) and LG3 on chr10 (2 markers). Each set is internally consistent and kept.

## Lift-bias check (`lift_bias.tsv`)
The V1.1 scaffold positions cannot be compared with V3 before placement, so the check is marker density on V3:
- 61 of 222 anchored markers and 58 of 194 used markers sit inside v2 calls (27.5% and 29.9%).
- The calls cover 118.1 of 468.0 Mb (25.2%).
- So the repeat-rich calls are **not** under-anchored. 92.9% of the AFLP sequences placed.

## recomb_profile medians (`compare_chrom.tsv`): not interpretable as they stand
- call_share_len 0.187, call_share_co 0.032, in_out_ratio 0.194.
- LRR 4.36 Mb vs call 2.87 Mb; Jaccard 0.082.
- These medians mostly reflect **where markers exist**, not recombination. Outside the first and last marker of each
  chromosome no CO can be called, so density is 0 there. Five chromosomes have no markers. Many calls lie outside the
  marker span: on 11 of the 22 chromosomes with markers, no marker is inside the call.

A fair comparison restricts both sides to the span between the first and last marker (`edges.tsv`). Eleven
chromosomes have markers both inside and outside their call:
- median cM/Mb **6.98 inside vs 9.37 outside** (median ratio 0.76);
- length-weighted **7.77 inside vs 7.66 outside**.

| chr | call (Mb) | cen (Mb) | cM/Mb in call (in span) | cM/Mb outside call (in span) |
|---|---|---|---|---|
| 2 | 21.50-25.02 | 15.02 | 12.92 | 7.68 |
| 3 | 2.12-6.89 | 5.20 | 11.33 | 5.31 |
| 4 | 6.09-6.93 | 17.98 | 2.30 | 2.67 |
| 6 | 14.47-17.16 | 1.20 | 6.98 | 9.59 |
| 7 | 5.07-14.34 | 8.06 | 8.28 | 9.37 |
| 8 | 5.05-7.23 | 6.78 | 5.12 | 8.89 |
| 11 | 0.67-13.94 | 11.04 | 5.35 | 7.55 |
| 13 | 6.02-10.17 | 6.56 | 9.99 | 10.71 |
| 22 | 11.55-13.79 | 11.56 | **2.00** | 10.43 |
| 23 | 0.67-3.54 | 3.28 | 28.72 | 38.04 |
| 25 | 5.21-10.40 | 7.05 | 4.22 | 21.29 |

## Reading
- **The calls are not recombination-cold here.** Within the spans covered by markers, crossover density inside the v2
  calls is about the same as outside (length-weighted 7.8 vs 7.7 cM/Mb). That fits Lang et al. 2018 (Fig. 3a): an even
  recombination rate along V3 chromosomes and no large heterochromatic blocks.
- **Some calls do show a deficit:**
  - chr22, call at the centromere: 2.0 vs 10.4 cM/Mb.
  - chr25 and chr8: about 0.2x and 0.6x.
- **Other calls recombine at or above the chromosome rate:** chr2 and chr3. On chr3 the call contains the centromere.
- **Resolution is coarse.** There are ~9 markers per chromosome, so CO intervals are several Mb. Edge sharpness and
  the width of a low-recombination region cannot be judged.
- **This fallback is weak.** It rests on in-silico AFLP anchors and covers 22 chromosomes partially. The Lang 2018
  GoldenGate table (4,220 SNPs, 539 meioses) would replace it directly once obtained. The script's per-line CO caller
  can take that genotype matrix with minor changes.
