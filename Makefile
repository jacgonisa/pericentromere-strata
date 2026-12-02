# Rebuild the paper's tables and figures from the committed data (minutes, no downloads):
#   make tables figures     or     make check   (rebuild and compare with the committed versions)
# The upstream stages need downloads and external tools; see README.md.
.PHONY: all tables figures check calls

all: tables figures

tables:
	bash scripts/pericentromeres/tables.sh

figures:
	bash scripts/figures/build_all.sh

check:
	bash tests/reproduce.sh

calls:   # needs the mapper (external/README.md) and the track-stage inputs in scratch/
	bash scripts/pericentromeres/run_all.sh
