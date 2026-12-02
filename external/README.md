# External dependency: the pericentromere mapper

Pericentromeres were called with a mapper written by Piotr Włodzimierz (R, GenomicRanges), version 2
(`55_map_centromeric_regions_v2.R`, primary calls) with version 1 (`55_map_centromeric_regions_cli.R`) as a
check. The mapper is developed and released separately and is **not part of this repository**:
⟦release URL / citation, P. Włodzimierz⟧.

Everything downstream of the mapper runs without it: its outputs for all 19 genomes are committed in
`results/pericen/<sp>/{v2,v1}/` (`<genome>_genome_metadata.csv`, `<genome>_centromeric_arrays.csv`), and the
per-window scores behind Fig. 1d in `results/pericen/athaliana/v2_dump/`.

To rerun the calls:

1. Put the two mapper scripts in `external/pericentromere_mapper/` (or set `MAPPER_DIR`).
2. `bash scripts/pericentromeres/local_mapper_copies.sh` derives the copies we ran, by two mechanical
   edits: the per-chromosome PDF loops are skipped (`*_noplot.R`; calls unchanged, about ten times faster), and a
   v2 copy also writes the per-window scores (`*_v2_noplot_dump.R`). The script prints what it changed.
3. `bash scripts/pericentromeres/run_all.sh` (needs the inputs from the track stage in `scratch/`).
