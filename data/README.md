# Data

Tab-separated with a header row unless stated otherwise. BED files are 0-based, half-open; mapper coordinates
are 1-based. Fractions run from 0 to 1. Where each file comes from is listed in `../datasets.tsv`.

## Main tables

| File | Made by | Contents |
|---|---|---|
| `pericentromere_calls.tsv` | `code/calls/collect.py` | One row per genome × mapper version (v2 primary, v1 check) × chromosome |
| `pericentromere_species_metrics.tsv` | `code/calls/metrics.py` | One row per genome: the values plotted in Figs 2 and 3 |
| `Table_S1.tsv` | `code/calls/table_s1.py` | Table S1: settings, centromere source and summary of the calls per genome |
| `profiles/<sp>.tsv` | `code/tracks/` | Telomere-to-centromere profiles (Figs 2, 3a) |
| `Table_S3.tsv` | `code/recombination/make_table_s3.py` | Table S3: crossover, genetic and recombination-rate datasets per genome (source, original assembly, unit) and the comparison with the pericentromere calls: share of length and of crossovers inside the call, pooled density inside / outside, contrast, folded call boundary `x_peri_median` and crossover-cold boundary `x_co_median` (TEL = 0, CEN = 1), median length of the cold region relative to the call |
| `recombination/` | `code/recombination/` | Per genome (`<genome>/`): `events.tsv` (crossovers on our assembly: chrom, start, end, weight; first line `# meioses=N` where meioses are counted; *Marchantia*: `rate.bed`, cM/Mb per window), `co_profile.tsv` (crossover density folded TEL→CEN, Figs 3a and S2), `co_windows.bed` (crossover density per window along each chromosome, no header: chrom, start, end, density; empty where crossovers cannot be seen; the site's per-chromosome view), `compare_chrom.tsv` (per chromosome: inside/outside the call, crossover-cold region and its edges), `co_fold.tsv` (folded call and cold-region boundaries per arm), `span.bed` (marker datasets only: first to last marker per chromosome, the stretch where crossovers can be seen); jujube also has `events_by_parent.tsv`, `f1_qc.tsv`, `blind_regions.tsv`, `linkage_breaks.tsv` and `parent_inout.tsv` from calling crossovers in the F1 reads and `README.md` (source, processing, lift and checks); `summary.tsv` (one row per genome) and `sources.tsv` |
| `centromeres/<sp>.tsv` | `code/tracks/` | Centromere interval per chromosome (`chrom`, `cen_start`, `cen_end`); how each was placed is in Table S1 |
| `trash_arrays/<sp>.bed.gz` | `code/annotation/trash.sh`, `trash_arrays.py` | TRASH 2.7.2 tandem-repeat arrays, all that the calls use, no header: chromosome, start, end, period (median repeat width, bp), TRASH class, number of repeats |
| `gene_spans/<sp>.helixer.bed.gz` | `code/annotation/helixer.sh` | Helixer 0.3.6 gene spans (*Luzula*: the atlas Helixer run, see the script's header), no header: chromosome, start (0-based), end, gene ID, ., strand. The calls' gene term reads them for every genome except *Rosa canina* and *Anthoceros agrestis* (published models), and so do the profiles' gene lines. The full gene models are on Zenodo with the paper |
| `tandem_arrays/<sp>.bed.gz` | FasTAN + `tanbed` | FasTAN tandem-repeat arrays ≥ 1 kb, no header: chromosome, start, end, period (bp), identity × 1000. Used for the core satellite share. *Anthoceros agrestis* has no tandem-repeat run: its file is one 1-kb placeholder row (the mapper needs at least one), so its repeats term is 0 |
| `te_annotations/<sp>.EDTA.*` | `code/annotation/edta.sh` | EDTA 2.3.0 annotations made here for genomes without one: `TEanno.gff3.gz` (whole genome), `TEanno.sum`, `TElib.fa.gz` |

`pericentromere_calls.tsv`

| Column | Meaning |
|---|---|
| `species`, `version`, `mode` | Genome key (as in `code/calls/species.tsv`), mapper version, and mode: `sat` (core = centromeric satellite arrays), `te` (satellite-free; core = peak of the smoothed score) or `holo` (holocentric) |
| `chromosome`, `size` | Chromosome name and length (bp) |
| `cen_start`, `cen_end` | Centromeric core (bp); 0 when the core is not a satellite array |
| `peri_start`, `peri_end` | Pericentromere interval (bp); for holocentric calls, the span of all intervals |
| `n_peri_intervals` | Number of intervals (1 for monocentric calls) |
| `peri_frac` | Breadth: bp in the pericentromere / chromosome length |
| `contrast` | Wall contrast: Cohen's *d* between window scores inside and outside the interval (not defined in holocentric mode) |
| `cen_arrays_starts`, `cen_arrays_ends` | `;`-separated centromeric array coordinates |

`pericentromere_species_metrics.tsv`: `n_chr_folded`, the chromosomes placed on the folded axis, and
`n_chr_call_off_centromere`, those whose interval does not contain the centromere midpoint (`centromeres/`) and
which are therefore not folded; `x_peri_median`, `x_peri_q1`, `x_peri_q3`, the folded position where the wall
starts (telomere 0, centromere 1; Fig. 2 shading); `peri_frac_median`; `contrast_median`; `core_sat_share`, the
median fraction of each centromere interval covered by FasTAN tandem arrays ≥ 10 kb (`tandem_arrays/`; Fig. 3b).

`profiles/<sp>.tsv`: `species`, `bin` (0–99), `x` (bin centre, telomere 0 → centromere 1), `feature` (gene, TE,
satellite, GC, CENH3, H3K9me1/2, H3K27me3, H3K4me3, mCG, mCHG), `value` (mean over chromosome arms: covered
fraction, ChIP enrichment or methylation fraction) and `relative` (`value` scaled 0–1 within the feature).
`stuberosum.tsv` and `zmays.tsv` are the profiles of the genomes called as `stuberosum_t2t` and `zmays_t2t`;
both potato's profile and its calls are on Desiree hap2 (folded on `centromeres/stuberosum_t2t.tsv`).

## `supporting/`

| File | Made by | Contents |
|---|---|---|
| `pericentromere_summary.tsv` | `collect.py` | Per genome: medians of the v2 calls and v1–v2 agreement (Jaccard index) |
| `pericentromere_fold.tsv` | `metrics.py` | Each v2 interval edge on the folded axis, one row per chromosome arm |
| `pericentromere_ltr_proxy_check.tsv` | `checks.py` | *A. thaliana*: LTR-only vs all-TE-as-LTR calls (Methods S1) |
| `rosa_pericentromere_by_class.tsv` | `checks.py` | *Rosa canina* calls with the subgenome and class of each chromosome (from `rcanina_chromosomes.tsv`) |
| `luzula_array_metrics.tsv`, `luzula/*.bed` | `luzula_array_metrics.py`, `code/tracks/` | *Luzula sylvatica* 100-kb windows (satellite, gene and TE cover, CENH3, H3K9me2) and array summary (Fig. 2e) |
| `athaliana_window_scores.csv` | mapper (`run_all.sh`, step 2) | *A. thaliana* per-window scores (Fig. 1d) |
| `canonical_*.tsv` | `code/figures/canonical_profiles.R` | Idealised profiles for Fig. 1b,c (not measured data) |
| `timetree_*` | TimeTree 5 | Time tree behind Fig. 3a and how it was built (`timetree_provenance.md`) |
