#!/usr/bin/env bash
# TRASH (trash-py 2.7.2; Wlodzimierz et al. 2023) on one genome, with the parameters of the DToL centromere-atlas
# TRASH runs (-m 1000 -i 7): the chromosomes the profiles analyse (scratch/<sp>/windows.bed, from code/tracks/),
# cut from scratch/<sp>/genome.fa. TRASH writes scratch/<sp>/trash/<sp>_arrays.csv and its other tables;
# code/annotation/trash_arrays.py then writes data/trash_arrays/<sp>.bed.gz, the tandem arrays of the calls.
# Not run here: Luzula sylvatica (the atlas TRASH run of the same assembly is used) and Anthoceros agrestis and
# Triticum aestivum (FasTAN arrays, data/tandem_arrays/).
#   usage: bash code/annotation/trash.sh SP [PROCESSES]      (needs trash-py and samtools on PATH)
set -euo pipefail
SP=$1; PROCS=${2:-4}
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$ROOT"
out=scratch/$SP/trash; mkdir -p "$out"
cut -f1 "scratch/$SP/windows.bed" | awk '!seen[$0]++' > "$out/chromosomes.txt"
samtools faidx "scratch/$SP/genome.fa" -r "$out/chromosomes.txt" > "$out/$SP.fa"
trash-py -f "$out/$SP.fa" -o "$out" -n "$SP" -m 1000 -i 7 -p "$PROCS" -q > "$out/$SP.log" 2>&1
rm -f "$out/$SP.fa" "$out/$SP.fa.fai"
python3 code/annotation/trash_arrays.py "$SP"
