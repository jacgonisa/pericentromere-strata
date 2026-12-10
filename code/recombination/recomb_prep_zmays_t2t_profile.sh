#!/usr/bin/env bash
# Runs scripts/recomb_profile.py for zmays_t2t with config/centromeres/zmays.tsv: recomb_profile.py reads
# config/centromeres/<SP>.tsv, and config/centromeres/zmays_t2t.tsv does not exist (2026-12-10). zmays.tsv holds the
# Mo17 T2T centromeres (e.g. chr1 137.3-138.8 Mb = the chr1 CentC arrays of the zmays_t2t v2 call). The shared script
# is not edited: a copy with only the centromere path (and the repo root) changed is written to scratch and run.
set -euo pipefail
R=/mnt/ssd-4tb/REVIEW
C=$R/scratch/recomb/work_maize/recomb_profile_cenzmays.py
mkdir -p "$(dirname "$C")"
sed -e "s|^R = Path(__file__).resolve().parents\[1\]|R = Path(\"$R\")|" -e 's|f"{SP}.tsv"|"zmays.tsv"|g' \
    $R/scripts/recomb_profile.py > "$C"
/home/jg2070/miniforge3/bin/python3 "$C" zmays_t2t
