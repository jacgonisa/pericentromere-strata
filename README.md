# Walls and cores: pericentromeric strata across green plant genomes

Code and data for

> González Isa J, Włodzimierz P, Henderson IR. **Walls and cores: pericentromeric strata as a measurable axis
> of plant chromosome evolution.** *New Phytologist* (Viewpoint), in preparation.

The paper treats the pericentromere as a measurable chromosomal stratum. For 19 genomes across
Viridiplantae, a pericentromere mapper scores equal windows along each chromosome by LTR retrotransposon,
tandem-repeat and gene content and calls the pericentromere as the interval around the centromeric core
that best separates high- from low-scoring windows. Two numbers describe each call, its **breadth**
(fraction of the chromosome) and its **contrast** (Cohen's *d*). Comparing them with the satellite share of
the core places each genome on two axes: walled or naked, and satellite or transposon core.

An interactive version of the profiles and calls: https://jacgonisa.github.io/pericentromere-strata-atlas/

## Quick start

The committed data are enough to rebuild every table and figure in a few minutes, with no downloads:

```bash
conda env create -f environment.yml
conda activate pericentromere-strata
make check      # rebuild tables and Figs 1-3, compare with the committed versions
```

`make tables` and `make figures` run the two steps separately. `make check` ends with
`all outputs reproduced` when every table matches byte for byte, all figure text matches, and Figs 1–3 match
pixel for pixel. The pixel comparison depends on the fonts and cairo version: on a system without Arial
(or the metric-identical Liberation Sans) the images can differ while the tables still match.

## What is in the repository

```
config/                 per-species parameters
  pericen_species.tsv     mapper inputs: TE source, centromeric satellite and period band, mode
  centromeres/<sp>.tsv    centromere intervals used to fold arms (telomere 0 -> centromere 1);
                          how each was placed: Table S1 and scripts/tracks/README.md
  rcanina_chromosomes.tsv Rosa canina accession -> subgenome
data/                   derived tables (column dictionary in data/README.md)
  pericentromere_calls.tsv            one row per species x version x chromosome
  pericentromere_species_metrics.tsv  the values plotted in Figs 2-3
  tandem_arrays/<sp>.bed.gz           FasTAN tandem-repeat arrays >= 1 kb
  ...
tracks/<sp>.tsv         telomere-to-centromere feature and epigenome profiles
results/pericen/<sp>/   mapper outputs (v2 primary, v1 check), small CSVs
tables/Table_S1.tsv     Table S1
figures/                Figs 1-3 (PDF, SVG with editable text, PNG) and every panel at final size
scripts/
  tracks/               stage 1: genomes and epigenomes -> tracks, tandem arrays, centromeres
  pericentromeres/      stage 2: mapper inputs -> calls -> tables
  figures/              stage 3: tables -> figures
docs/data_sources.tsv   every public dataset used, with accessions
external/README.md      the pericentromere mapper (released separately)
tests/                  the reproducibility check behind `make check`
```

## Pipeline

```
public assemblies, annotations, ChIP-seq and bisulfite reads          docs/data_sources.tsv
   │  stage 1  scripts/tracks/            FasTAN arrays, windows, TEL→CEN profiles     downloads; hours per genome
   ▼
tracks/<sp>.tsv   data/tandem_arrays/   config/centromeres/   scratch/<sp>/ (not committed)
   │  stage 2  scripts/pericentromeres/   mapper (external) → calls → metrics           needs the mapper
   ▼
results/pericen/   data/pericentromere_*.tsv   tables/Table_S1.tsv
   │  stage 3  scripts/figures/           Figs 1–3                                     ~1 min
   ▼
figures/
```

**Stage 1, tracks** (`scripts/tracks/`, details and a per-species recipe in
[`scripts/tracks/README.md`](scripts/tracks/README.md)). For each genome: download the assembly and
annotations, call tandem-repeat arrays with FasTAN, define windows and the centromere, and build
telomere-to-centromere profiles of genes, transposons, satellites and, where public data exist, CENH3,
H3K9me2 and CpG methylation. This stage was run once per genome as data became available; the scripts are
provided as run, with machine-specific paths replaced by tool names, and were not re-executed end to end for
this release. Its outputs are committed, so stages 2 and 3 do not need it.

**Stage 2, pericentromere calls** (`scripts/pericentromeres/`). `prep.py` converts each genome's
stage-1 outputs (windows, genes, transposons, tandem arrays) into the four inputs of the mapper, `run_species.sh` runs it with the parameters in
`config/pericen_species.tsv`, and `tables.sh` collects the outputs into the tables in `data/` and Table S1.
`run_all.sh` runs the whole stage, including the two extra runs used in the paper (the per-window scores of
Fig. 1d and the all-TE-as-LTR check in Methods S1). The mapper is released separately (see
[`external/README.md`](external/README.md)); its outputs are committed in `results/pericen/`, so
`tables.sh` runs without it.

**Stage 3, figures** (`scripts/figures/`). Each panel is drawn at its final size (169 mm wide, Arial
7 pt, lines ≥ 0.5 pt) and saved as SVG, PDF and PNG in `figures/panels/`; `assemble_figure.py` places the
panels at true size with their letters (`figures/Fig{1,2,3}_layout.json`).

## Figures and tables

| Output | Script | Inputs |
|---|---|---|
| Fig. 1a–c | `scripts/figures/fig1.R` | `data/canonical_*_profiles.tsv` (idealised, from `canonical_profiles.R`) |
| Fig. 1d | `scripts/figures/fig1.R` | `results/pericen/athaliana/v2_dump/athaliana.fa_window_scores.csv`, `data/pericentromere_calls.tsv` |
| Fig. 2a–d, f | `scripts/figures/fig2.R` | `tracks/{athaliana,osativa,creinhardtii,slycopersicum,ppatens}.tsv`, `data/pericentromere_species_metrics.tsv` |
| Fig. 2e | `scripts/figures/fig2.R` | `data/luzula/*.bed` |
| Fig. 3a | `scripts/figures/fig3a.R` | `data/timetree_review_species_tree.nwk` (see `data/timetree_provenance.md`), `tracks/*.tsv`, `data/pericentromere_calls.tsv`, `data/pericentromere_species_metrics.tsv` |
| Fig. 3b | `scripts/figures/fig3b.R` | `data/pericentromere_species_metrics.tsv` |
| Table S1 | `scripts/pericentromeres/table_s1.py` | `config/pericen_species.tsv`, `data/pericentromere_summary.tsv`, `data/pericentromere_species_metrics.tsv` |
| Methods S1 checks | `scripts/pericentromeres/checks.py` | `results/pericen/athaliana{,_allTE_as_LTR}/v2/`, `data/pericentromere_calls.tsv` |

## Software

Two conda environments: `environment.yml` for stages 2 and 3 (and the mapper), `environment-tracks.yml` for
stage 1. `make check` passes in a fresh `environment.yml` environment (Linux, R 4.5.3, ggtree 4.0.5) as well
as in the one used for the paper:

| Stage | Software (version used for the paper) |
|---|---|
| 2, 3 | R 4.3.3 with data.table 1.18.6.1, ggplot2 4.0.2, patchwork 1.3.2, ggrepel 0.9.6, ggnewscale 0.5.2, cowplot 1.2.0, ape 5.8.1, ggtree 3.10.1, svglite 2.2.2; GenomicRanges 1.54.1 (mapper) |
| 2, 3 | Python 3.12 with pandas 2.3.1, numpy 2.3.1, cairosvg 2.9.0, Pillow |
| 1 | FasTAN (G. Myers, commit d27f818) and `tanbed` (R. Durbin's alntools, commit 233bf8b), built from source |
| 1 | BEDTools 2.31.1, Bowtie2 2.5.5, Bismark 0.25.1, MethylDackel 0.6.1, SAMtools, NCBI `datasets`, BLAST+ `windowmasker`, Liftoff, miniprot, SeqKit |

FasTAN and `tanbed` are not packaged:

```bash
git clone https://github.com/thegenemyers/FASTAN && (cd FASTAN && git checkout d27f818 && make)
git clone https://github.com/richarddurbin/alntools && (cd alntools && git checkout 233bf8b && make)
```

Figures use Arial; on Linux the metric-identical Liberation Sans is used in its place (fonts-liberation).

## Data

All inputs are public; `docs/data_sources.tsv` lists each assembly, annotation and sequencing run with
its accession and what it was used for. Derived data in this repository (`data/`, `tracks/`,
`results/`, `tables/`) are released under CC BY 4.0; please cite the original data sources as well.

## Citation and licence

Please cite the article above ([`CITATION.cff`](CITATION.cff)). Code is released under the MIT licence
([`LICENSE`](LICENSE)); derived data under CC BY 4.0. The pericentromere mapper is the work of Piotr Włodzimierz
and is cited and licensed separately.
