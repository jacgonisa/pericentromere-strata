#!/usr/bin/env bash
# Gene line of a genome's TEL->CEN profile (data/profiles/<sp>.tsv) from the Helixer gene spans that the calls' gene
# term reads, data/gene_spans/<sp>.helixer.bed.gz (since 2026-12-04; before, the published gene models of datasets.tsv).
# The other lines (TE, satellite, GC, marks) are left as they are. Same steps as the gene line of compute_tracks.sh,
# with another gene file:
#   per window of scratch/<sp>/windows.bed (the windows of the genome's profile build; or WINDOWS=<bed>): fraction
#     covered by the gene spans -> scratch/<sp>/genecov_<TAG>.bed
#   folded TEL(0)->CEN(1) by metaprofile.py (100 bins, arms split at the centromere midpoints of
#     data/centromeres/<sp>.tsv) -> scratch/<sp>/gene_track_<TAG>.tsv
#   its 100 gene rows replace the gene rows of data/profiles/<sp>.tsv (REPLACE=0: write and compare only).
# With GENES=<the published gene spans> TAG=published REPLACE=0 it reproduces the earlier line. Only for profiles on the
# same assembly as the calls (not potato: data/profiles/stuberosum.tsv is on DM SolTub_3.0, the calls on De_hap2).
# Maize: calls zmays_t2t, profile zmays: TRACK=zmays.
#   usage: [TRACK=<profile name>] [GENES=<bed[.gz]>] [WINDOWS=<bed>] [TAG=helixer] [REPLACE=1] \
#            bash code/tracks/gene_track.sh SP      (bedtools and python3 on PATH)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
SP=$1; TRACK=${TRACK:-$SP}; TAG=${TAG:-helixer}; REPLACE=${REPLACE:-1}
D=$ROOT/scratch/$SP; T=$ROOT/data/profiles/$TRACK.tsv; CEN=$ROOT/data/centromeres/$TRACK.tsv
G=${GENES:-$ROOT/data/gene_spans/$SP.helixer.bed.gz}; [[ "$G" = /* ]] || G=$ROOT/$G
W=${WINDOWS:-$D/windows.bed}; [[ "$W" = /* ]] || W=$ROOT/$W
for f in "$G" "$W" "$D/chrom.sizes" "$T" "$CEN"; do
  [ -s "$f" ] || { echo "[$SP] missing $f"; exit 1; }
done
zcat -f "$G" | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge -i - > "$D/genes_${TAG}_merged.bed"
bedtools coverage -a "$W" -b "$D/genes_${TAG}_merged.bed" 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > "$D/genecov_$TAG.bed"
(cd "$D" && python3 "$ROOT/code/tracks/metaprofile.py" --dir . --sizes chrom.sizes --cen "$CEN" --species "$TRACK" \
   --nbins 100 --tracks "gene:genecov_$TAG.bed" --out "gene_track_$TAG.tsv")
python3 - "$D/gene_track_$TAG.tsv" "$T" "$REPLACE" <<'EOF'
import sys
new_f, track_f, replace = sys.argv[1], sys.argv[2], sys.argv[3] == "1"
new = open(new_f).read().rstrip("\n").split("\n")
old = open(track_f).read().rstrip("\n").split("\n")
assert new[0] == old[0], f"header differs: {new[0]!r} vs {old[0]!r}"
g = {l.split("\t")[1]: l for l in new[1:] if l.split("\t")[3] == "gene"}
assert len(g) == 100, f"{len(g)} gene bins"
cur = {l.split("\t")[1]: l for l in old[1:] if l.split("\t")[3] == "gene"}
assert len(cur) == 100, f"{track_f} has {len(cur)} gene rows"
dv = max(abs(float(g[b].split("\t")[4]) - float(cur[b].split("\t")[4])) for b in g)
print(f"{track_f}: gene line {'identical' if all(g[b] == cur[b] for b in g) else f'differs (max |value diff| {dv:.4g})'}")
if replace:
    out = [old[0]] + [g[l.split("\t")[1]] if l.split("\t")[3] == "gene" else l for l in old[1:]]
    open(track_f, "w").write("\n".join(out) + "\n")
    print(f"{track_f}: gene line replaced from {new_f}")
EOF
