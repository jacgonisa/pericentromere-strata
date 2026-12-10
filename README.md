# Walls and cores: pericentromeric strata across green plant genomes

Code and data for González Isa J, Włodzimierz P, Henderson IR. *Walls and cores: pericentromeric strata as a
measurable axis of plant chromosome evolution.* New Phytologist (Viewpoint), in preparation.

**Website: https://jacgonisa.github.io/pericentromere-strata/**. An interactive tree of the 19 genomes: pick
one for its telomere-to-centromere profile, its pericentromere call on each chromosome and every dataset behind
it, from what we fetched (assemblies, annotations, ChIP-seq and methylation runs, each linked to its archive) to
what we generated (linked to this repository). Where crossover data exist, the profile also shows crossover density and the crossover-cold region (Fig. S2). A compass view places the genomes as in Fig. 3b. The page reads
[`datasets.tsv`](datasets.tsv) and the tables in `data/` directly, so it always shows the committed numbers.

```
datasets.tsv     every dataset fetched and generated
data/            pericentromere calls, Tables S1 and S3, telomere-to-centromere profiles, centromeres,
                 tandem-repeat arrays (TRASH, FasTAN), TE annotations made here, crossovers (recombination/)
figures/         figure1/, figure2/, figure3/, figureS2/: each figure (PDF, PNG) and its panels
code/tracks/     genomes and epigenomes -> profiles, centromeres, tandem-repeat arrays
code/annotation/ TRASH and EDTA runs -> tandem-repeat arrays, TE annotations
code/calls/      pericentromere calls -> tables
code/recombination/ published crossover and genetic maps -> crossovers on our assemblies, compared with the calls
code/figures/    tables -> Figs 1-3 and S2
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
