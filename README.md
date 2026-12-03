# Walls and cores: pericentromeric strata across green plant genomes

Code and data for González Isa J, Włodzimierz P, Henderson IR. *Walls and cores: pericentromeric strata as a
measurable axis of plant chromosome evolution.* New Phytologist (Viewpoint), in preparation.

**Datasets: https://jacgonisa.github.io/pericentromere-strata/**. An interactive tree of the 19 genomes, with
every dataset we fetched (assemblies, annotations, ChIP-seq and methylation runs, each linked to its archive)
and every file we generated (linked to this repository). The page is built from
[`datasets.tsv`](datasets.tsv), which holds the same list as a table.

```
datasets.tsv     every dataset fetched and generated
data/            pericentromere calls, Table S1, telomere-to-centromere profiles, centromeres,
                 tandem-repeat arrays (TRASH, FasTAN), TE annotations made here
figures/         figure1/, figure2/, figure3/: each figure (PDF, PNG) and its panels
code/tracks/     genomes and epigenomes -> profiles, centromeres, tandem-repeat arrays
code/annotation/ TRASH and EDTA runs -> tandem-repeat arrays, TE annotations
code/calls/      pericentromere calls -> tables
code/figures/    tables -> Figs 1-3
```

To rebuild Table S1 and the figures from the committed data (about a minute):

```bash
conda env create -f environment.yml && conda activate pericentromere-strata
bash code/calls/tables.sh
bash code/figures/make_figures.sh
```

Rebuilding the profiles and the calls themselves needs the raw data and the pericentromere mapper; see
[`code/tracks/README.md`](code/tracks/README.md) and [`code/calls/README.md`](code/calls/README.md). The
columns of every table are described in [`data/README.md`](data/README.md).

Code is released under the MIT licence and derived data under CC BY 4.0. Please also cite the original data
sources listed in `datasets.tsv`.
