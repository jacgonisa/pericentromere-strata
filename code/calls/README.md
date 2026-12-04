# Pericentromere calls

Pericentromeres were called with the pericentromere mapper of Piotr Włodzimierz (R, GenomicRanges):
version 2 (`55_map_centromeric_regions_v2.R`) for the calls in the paper, version 1
(`55_map_centromeric_regions_cli.R`) as a check. The mapper is released separately by its author and is not
included here.

| File | What it does |
|---|---|
| `species.tsv` | per-genome settings: transposon source, centromeric satellite and its period band, mode (`sat`, `te`, `holo`), extra `prep.py` arguments (the tandem arrays to use) |
| `prep.py` | converts a genome's windows (from `code/tracks/`), genes (Helixer gene spans, `data/gene_spans/`, via `--genes` in `species.tsv`; *Rosa canina* and *Anthoceros agrestis*: the published models from `code/tracks/`), transposons and tandem arrays into the mapper's four inputs. Tandem arrays: TRASH (`data/trash_arrays/`, `code/annotation/`); *Anthoceros agrestis* has no tandem-repeat run (one placeholder row, `data/tandem_arrays/`) |
| `te_gff.py` | classified TE annotations (EDTA runs in `data/te_annotations/`; the *Rosa canina* and *Luzula sylvatica* sources in its header) -> `scratch/<sp>/te_edta.gff3.gz`, one row per element |
| `run_species.sh`, `run_mapper.sh` | run both mapper versions for one genome into `results/pericen/<sp>/` |
| `run_all.sh` | everything: all 19 genomes, the per-window scores of Fig. 1d, the all-TE-as-LTR check, then the tables |
| `collect.py`, `checks.py` | mapper outputs -> `data/pericentromere_calls.tsv` and the two Methods S1 checks |
| `tables.sh` | from the committed calls: `metrics.py` (folded wall position, core satellite share), `luzula_array_metrics.py`, `table_s1.py` |

`run_all.sh` needs the mapper in `$MAPPER_DIR` (default `external/pericentromere_mapper/`). It first writes the TE
inputs with `te_gff.py`, then makes two
mechanical copies of the mapper: one skips the per-chromosome PDF plots (same calls, about ten times faster),
and the other also writes the per-window scores. `tables.sh` needs neither the mapper nor the raw data.
