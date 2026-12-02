#!/usr/bin/env bash
# Derive the two local variants of the pericentromere mapper used for the paper from a mapper
# release in $MAPPER_DIR (default external/pericentromere_mapper; see external/README.md):
#   55_map_centromeric_regions_{v2,cli}_noplot.R  per-chromosome PDF loops skipped; calls unchanged, ~10x faster
#   55_map_centromeric_regions_v2_noplot_dump.R   also writes <genome>_window_scores.csv (Fig. 1d)
# The edits are mechanical (sed/awk below), so the calls are those of the release.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
D="${MAPPER_DIR:-$ROOT/external/pericentromere_mapper}"
for s in 55_map_centromeric_regions_v2 55_map_centromeric_regions_cli; do
  [ -f "$D/$s.R" ] || { echo "not found: $D/$s.R (see external/README.md)"; exit 1; }
  sed 's/for(j in which\.chromosomes\.in\.table) {/for(j in integer(0)) { # NOPLOT (local copy): plotting skipped, calls unchanged/' \
    "$D/$s.R" > "$D/${s}_noplot.R"
  echo "wrote $D/${s}_noplot.R ($(grep -c NOPLOT "$D/${s}_noplot.R") plotting loops skipped)"
done
DUMP='write.csv(do.call(rbind, lapply(seq_along(window_scores), function(j) if(!is.null(window_scores[[j]])) cbind(chromosome = genome_metadata$chromosome.name[j], window_scores[[j]]))), file = paste0(out_dir, "/", fasta_name, "_window_scores.csv"), row.names = FALSE) # DUMP (local copy only)'
awk -v dump="$DUMP" '{ print } /window_scores <- compute_window_scores\(mask_cen = (TRUE|FALSE)\)/ { print "    " dump }' \
  "$D/55_map_centromeric_regions_v2_noplot.R" > "$D/55_map_centromeric_regions_v2_noplot_dump.R"
echo "wrote $D/55_map_centromeric_regions_v2_noplot_dump.R ($(grep -c 'DUMP (local' "$D/55_map_centromeric_regions_v2_noplot_dump.R") window-score dumps)"
