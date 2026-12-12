# Crossover check of the pericentromere calls

Published crossover positions, genetic maps and recombination-rate maps were placed on our assemblies and compared
with the pericentromere calls (Fig. S2, Table S3, Methods S1). Results and per-genome notes are in
[`data/recombination/`](../../data/recombination/); the sources are listed in
[`data/recombination/sources.tsv`](../../data/recombination/sources.tsv).

```
recomb_prep_<genome>.py   download one study's crossovers / map, convert it, lift it -> data/recombination/<genome>/events.tsv
                          (Marchantia: rate.bed); jujube: recomb_prep_zjujuba*.{sh,py} re-call crossovers from the
                          Yan et al. 2022 F1 reads (no lift); A. lyrata: an F2 hidden Markov model on the
                          Hämälä et al. 2017 ddRAD genotypes (raw genotype switches double the crossover count)
recomb_lift.py            move positions from the study's assembly onto ours: +-250 bp around each position aligned with
                          minimap2 -x sr, kept at MAPQ >= 30 over >= 80% of the flank, placed by walking the alignment
recomb_spans.py           marker datasets: first-last marker per chromosome -> span.bed (density is computed
                          within it; windows outside and chromosomes without markers are missing, not zero)
recomb_profile.py         per-window crossover density, folded TEL->CEN; per chromosome: inside/outside the call, and the
                          crossover-cold region (smoothed density < 0.25 x chromosome mean, outward from the centromere)
                          -> co_profile.tsv, compare_chrom.tsv, co_fold.tsv
recomb_summary.py         one row per genome -> data/recombination/summary.tsv
make_table_s3.py          Table S3 -> data/Table_S3.tsv
```

These scripts were run in the authors' working tree: they read the profile windows and assemblies from the
pipeline of [`code/tracks/`](../tracks/) (`scratch/<genome>/windows.bed`, `genome.fa`), centromeres from
`config/centromeres/` (here [`data/centromeres/`](../../data/centromeres/)), profiles from `tracks/` (here
[`data/profiles/`](../../data/profiles/)) and write to `results/recombination/` (here `data/recombination/`). Tool
paths at the top of each script point to the authors' conda environments; edit them to your own. The figures that use
these results (Figs 3a and S2) are rebuilt from the committed tables by `code/figures/make_figures.sh`.
