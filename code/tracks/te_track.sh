#!/usr/bin/env bash
# TE line of a genome's TEL->CEN profile (data/profiles/<sp>.tsv) from the classified TE annotation that the calls'
# LTR term reads, scratch/<sp>/te_edta.gff3.gz (code/calls/te_gff.py, from data/te_annotations/<sp>.EDTA.TEanno.gff3.gz).
# Used for the genomes annotated with EDTA in this study (Chlorella 2026-12-03, A. lyrata 2026-12-04); the other lines
# (gene, satellite, GC) are left as they are.
#   per window of scratch/<sp>/windows.bed: fraction covered by the merged elements (all classes)
#     -> scratch/<sp>/tecov_edta.bed
#   folded TEL(0)->CEN(1) by metaprofile.py (100 bins, arms split at the centromere midpoints of
#     data/centromeres/<sp>.tsv, as compute_tracks.sh) -> scratch/<sp>/te_track_edta.tsv
#   its 100 TE rows replace the TE rows of data/profiles/<sp>.tsv in place, or are appended when the profile had no
#     TE line (Chlorella).
# Only for profiles on the same assembly as the calls (not potato: data/profiles/stuberosum.tsv is on DM SolTub_3.0,
# the calls on De_hap2). Maize: calls zmays_t2t, profile zmays: TRACK=zmays.
#   usage: [TRACK=<profile name>] bash code/tracks/te_track.sh SP      (bedtools and python3 on PATH)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
SP=$1; TRACK=${TRACK:-$SP}
D=$ROOT/scratch/$SP; T=$ROOT/data/profiles/$TRACK.tsv; CEN=$ROOT/data/centromeres/$TRACK.tsv
for f in "$D/te_edta.gff3.gz" "$D/windows.bed" "$D/chrom.sizes" "$T" "$CEN"; do
  [ -s "$f" ] || { echo "[$SP] missing $f"; exit 1; }
done
zcat "$D/te_edta.gff3.gz" | awk -F'\t' 'BEGIN{OFS="\t"} !/^#/ && NF>=9 {print $1, $4-1, $5}' \
  | sort -k1,1 -k2,2n | bedtools merge -i - > "$D/te_edta_merged.bed"
bedtools coverage -a "$D/windows.bed" -b "$D/te_edta_merged.bed" 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$7}' | sort -k1,1 -k2,2n > "$D/tecov_edta.bed"
(cd "$D" && python3 "$ROOT/code/tracks/metaprofile.py" --dir . --sizes chrom.sizes --cen "$CEN" --species "$TRACK" \
   --nbins 100 --tracks "TE:tecov_edta.bed" --out te_track_edta.tsv)
python3 - "$D/te_track_edta.tsv" "$T" <<'EOF'
import sys
new_f, track_f = sys.argv[1], sys.argv[2]
new = open(new_f).read().rstrip("\n").split("\n")
old = open(track_f).read().rstrip("\n").split("\n")
assert new[0] == old[0], f"header differs: {new[0]!r} vs {old[0]!r}"
te = {l.split("\t")[1]: l for l in new[1:] if l.split("\t")[3] == "TE"}
assert len(te) == 100, f"{len(te)} TE bins"
out, n = [old[0]], 0
for l in old[1:]:
    f = l.split("\t")
    if f[3] == "TE":
        out.append(te[f[1]]); n += 1
    else:
        out.append(l)
if n == 0:
    out += [te[b] for b in sorted(te, key=int)]
elif n != 100:
    sys.exit(f"{track_f} has {n} TE rows")
open(track_f, "w").write("\n".join(out) + "\n")
print(f"{track_f}: TE line {'replaced' if n else 'added'} (100 bins)")
EOF
awk '{s+=$3-$2} END {printf "TE cover (merged EDTA elements): %.2f Mb\n", s/1e6}' "$D/te_edta_merged.bed"
