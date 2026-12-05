# Annotations made here

Tandem repeats and transposons for the pericentromere calls, where the genome had no suitable annotation, and gene
models for every genome, so that all are annotated the same way. The scripts read the per-genome folders that
`code/tracks/` writes (`scratch/<sp>/genome.fa`, `windows.bed`).

| File | What it does |
|---|---|
| `trash.sh` | TRASH 2.7.2 (`trash-py -m 1000 -i 7`, the parameters of the DToL centromere-atlas runs) on a genome's analysed chromosomes, then `trash_arrays.py` |
| `trash_arrays.py` | TRASH arrays table -> `data/trash_arrays/<sp>.bed.gz` (chromosome, start, end, period = median repeat width, class, repeats), the `--tan` input of `code/calls/prep.py` |
| `helixer.sh` | Helixer 0.3.6 (`land_plant` model) on the chromosomes of the calls -> the full models (on Zenodo with the paper) and `data/gene_spans/<sp>.helixer.bed.gz`, the `--genes` input of `code/calls/prep.py` |
| `edta.sh` | EDTA 2.3.0 (bioconda container) on the chromosomes of the calls -> `data/te_annotations/<sp>.EDTA.*`; then `code/calls/te_gff.py` makes the mapper's TE input. The header lists the two fixes the container needs |

TRASH ran for 17 genomes here (*Triticum aestivum* last, 2026-12-04); *Luzula sylvatica* uses the atlas TRASH run of
the same assembly. *Anthoceros agrestis* has no tandem-repeat run (one placeholder row in `data/tandem_arrays/`). EDTA has
finished for *Chlorella sorokiniana* and *Arabidopsis lyrata* (used by the calls) and for *Chlamydomonas reinhardtii*,
*Marchantia polymorpha*, *Brachypodium distachyon* and *Oryza sativa* (published, not yet used: their calls still take soft-masked repeats, `code/calls/species.tsv`);
the other genomes that use soft-masked repeats follow as their runs finish. Helixer ran for 16 genomes here; *Luzula sylvatica* uses the atlas Helixer run of the
same assembly, *Rosa canina* the S27 authors' gene models and *Anthoceros agrestis* the published ones: its Helixer run (2026-12-04) missed most of the heterochromatic
(H3K9me1) and silent gene clusters of Hisanaga et al. (2023), so it is not used.
Until 2026-12-04 the calls used the published gene models (`datasets.tsv`); Methods S1 compares the two.
