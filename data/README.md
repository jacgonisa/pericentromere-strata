# Data

Derived data behind the figures and tables. Everything here is produced by a script in `scripts/`
(named per file below) or copied unchanged from a public source. Tab-separated, with a header row
unless stated otherwise. Coordinates are 0-based half-open (BED) for `.bed` files and 1-based for the
mapper outputs. Fractions are between 0 and 1.

## Pericentromere calls (`scripts/pericentromeres/`)

| File | Script | Contents |
|---|---|---|
| `pericentromere_calls.tsv` | `collect.py` | One row per species × mapper version (v2 primary, v1 check) × chromosome. |
| `pericentromere_summary.tsv` | `collect.py` | One row per species: medians of the v2 calls and v1–v2 agreement. |
| `pericentromere_fold.tsv` | `metrics.py` | Each v2 interval edge placed on the folded telomere (0) → centromere (1) axis, one row per chromosome arm. |
| `pericentromere_species_metrics.tsv` | `metrics.py` | One row per species: the values plotted in Figs 2–3. |
| `pericentromere_ltr_proxy_check.tsv` | `checks.py` | *A. thaliana*: LTR-only vs all-TE-as-LTR calls (Methods S1). |
| `rosa_pericentromere_by_class.tsv` | `checks.py` | *Rosa canina* v2 calls with the subgenome and chromosome class of each chromosome. |
| `luzula_array_metrics.tsv` | `luzula_array_metrics.py` | *Luzula sylvatica* satellite-array summary (holocentric mode, Fig. 2e). |

`pericentromere_calls.tsv`

| Column | Meaning |
|---|---|
| `species`, `version`, `mode` | Species key (as in `config/pericen_species.tsv`), mapper version, and mode of the call: `sat` (core = centromeric satellite arrays), `te` (satellite-free; core = peak of the smoothed score) or `holo` (holocentric). |
| `chromosome`, `size` | Chromosome name and length (bp). |
| `cen_start`, `cen_end` | Centromeric core (bp); 0 when the core is not a satellite array. |
| `peri_start`, `peri_end` | Pericentromere interval (bp); for holocentric calls, the span of all intervals. |
| `n_peri_intervals` | Number of intervals (1 for monocentric calls). |
| `peri_frac` | Breadth: bp covered by the pericentromere / chromosome length. |
| `contrast` | Wall contrast, Cohen's *d* between window scores inside and outside the interval (not defined in holocentric mode). |
| `cen_arrays_starts`, `cen_arrays_ends` | `;`-separated centromeric array coordinates. |

`pericentromere_summary.tsv`: `n_chr` chromosomes and `n_called` with an interval; `peri_frac_median`,
`peri_frac_q1`, `peri_frac_q3` breadth quantiles; `peri_Mb_median`, `cen_Mb_median` interval and core length
(Mb); `contrast_median`; `peri_frac_v1_median`; `v1_v2_jaccard_median`, the median Jaccard index of the v1
and v2 intervals.

`pericentromere_species_metrics.tsv`: `n_chr_folded` chromosomes placed on the folded axis and
`n_chr_call_off_centromere` whose interval does not contain the midpoint of the centromere interval (`config/centromeres/`; source per genome in Table S1), and which are therefore not folded; `x_peri_median`, `x_peri_q1`,
`x_peri_q3`, the folded position where the wall starts (Fig. 2 shading); `peri_frac_median`;
`contrast_median`; `core_sat_share`, the median fraction of each chromosome's centromere interval
(`config/centromeres/`) covered by FasTAN arrays ≥ 10 kb (Fig. 3b y axis).

## Inputs to the calls and to Fig. 2e

| File | Contents |
|---|---|
| `tandem_arrays/<sp>.bed.gz` | FasTAN tandem-repeat arrays ≥ 1 kb (no header): chromosome, start, end, repeat period (bp), identity × 1000. FasTAN commit d27f818, converted with `tanbed` (alntools commit 233bf8b). Shorter arrays are not used by any step. |
| `luzula/{satcov,genecov,tecov}.bed` | *L. sylvatica*, 100-kb windows (no header): chromosome, start, end, fraction covered by FasTAN satellite arrays, gene spans and soft-masked repeats. |
| `luzula/{CENH3,H3K9me2}.bed` | Same windows: ChIP-seq coverage (reads per window, normalised as in `scripts/tracks/`). |

## Idealised profiles and tree (Fig. 1b,c and Fig. 3a)

| File | Script / source | Contents |
|---|---|---|
| `canonical_chromosome_simulated_profiles.tsv` | `scripts/figures/canonical_profiles.R` | Idealised TEL→CEN curves (`x` 0–1, `feature`, `value` 0–1) for Fig. 1b. Not measured data. |
| `canonical_quadrant_tel_to_cen_profiles.tsv` | `scripts/figures/canonical_profiles.R` | The same per quadrant of the two axes (`wall` low/high × `satellite_state` low/high) for Fig. 1c. |
| `timetree_review_species_tree.nwk` | TimeTree 5 | Time tree of the sampled species (Newick, branch lengths in Myr); how it was built: `timetree_provenance.md`. Raw export and species list: `timetree_review_species_tree.raw.nwk`, `timetree_species_list.txt`. |
| `timetree_review_species_manifest.with_aristolochia.tsv` | TimeTree 5 | Tip label used for each species and whether it was matched directly, grafted or represented by a congener. |

The telomere-to-centromere profiles themselves are in `tracks/` (see `scripts/tracks/README.md`).
