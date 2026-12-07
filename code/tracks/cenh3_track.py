#!/usr/bin/env python3
"""CENH3 line of a genome's TEL->CEN profile (tracks/<sp>.tsv) from the ChIP and input bins of
scripts/pericen_cenh3_map.sh (results/pericen_cenh3/<sp>/bins.tsv, 10-kb first-mate counts, all MAPQ). Same
normalisation as the tomato line (code/tracks/run_tomato_cenh3_inputnorm.sh in the public repo): per profile window
of scratch/<sp>/windows.bed, log2((ChIP CPM + 1) / (input CPM + 1)), floored at 0 -> scratch/<sp>/CENH3_norm.bed;
folded TEL(0)->CEN(1) by scripts/metaprofile.py on config/centromeres/<sp>.tsv -> scratch/<sp>/CENH3_norm.profile.tsv;
its 100 rows replace any CENH3 rows of tracks/<sp>.tsv (or are appended). First used for jujube (Jacob, 2026-12-07:
"in the metaplot of jujuba cenh3 should be there as well"); then Brachypodium and potato (2026-12-07: "add also cenh3
line to fig3a ... with all genomes with that available").
  usage: scripts/pericen_cenh3_track.py SP [PROFILE]
PROFILE (default SP) names the profile, tracks/<PROFILE>.tsv, and its species column. Potato is the one case where
they differ: CENH3 was mapped onto Desiree hap2 (SP = stuberosum_t2t, whose CENH3 centromeres fold 9 chromosomes),
while the other lines of tracks/stuberosum.tsv come from DM v6.1, so its CENH3 line is folded on a different assembly.
"""
import subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
SP = sys.argv[1]
PROF = sys.argv[2] if len(sys.argv) > 2 else SP
D = R / "scratch" / SP
b = pd.read_csv(R / "results/pericen_cenh3" / SP / "bins.tsv", sep="\t", dtype={"chrom": str})
w = pd.read_csv(D / "windows.bed", sep="\t", header=None, names=["chrom", "start", "end"], dtype={"chrom": str})
W = int((w.end - w.start).mode()[0])
b["ws"] = (b.start // W) * W
agg = b.groupby(["chrom", "ws"], sort=False)[["chip", "input"]].sum().reset_index()
agg["chip"] = agg.chip / b.chip.sum() * 1e6
agg["input"] = agg.input / b.input.sum() * 1e6
agg["v"] = np.maximum(np.log2((agg.chip + 1) / (agg.input + 1)), 0)
m = w.merge(agg.rename(columns={"ws": "start"})[["chrom", "start", "v"]], on=["chrom", "start"], how="left")
assert m.v.notna().all(), "windows without bins"
m[["chrom", "start", "end"]].assign(v=m.v.round(6)).to_csv(D / "CENH3_norm.bed", sep="\t", header=False, index=False)
subprocess.run(["/home/jg2070/miniforge3/bin/python3", str(R / "scripts/metaprofile.py"), "--dir", ".",
                "--sizes", "chrom.sizes", "--cen", str(R / "config/centromeres" / f"{SP}.tsv"), "--species", PROF,
                "--nbins", "100", "--tracks", "CENH3:CENH3_norm.bed", "--out", "CENH3_norm.profile.tsv"],
               cwd=D, check=True, stdout=subprocess.DEVNULL)
# edit the profile as text, so the other lines keep their exact digits (scripts/strata_sync.py compares them as text)
T = R / "tracks" / f"{PROF}.tsv"
keep = [l for l in T.read_text().rstrip("\n").split("\n") if l.split("\t")[3:4] != ["CENH3"]]
new = (D / "CENH3_norm.profile.tsv").read_text().rstrip("\n").split("\n")[1:]
T.write_text("\n".join(keep + new) + "\n")
p = pd.read_csv(D / "CENH3_norm.profile.tsv", sep="\t")
print(f"{PROF} (from {SP}): {W // 1000}-kb windows; CENH3 line TEL bin {p.value.iloc[0]:.3f}, CEN bin {p.value.iloc[-1]:.3f}, "
      f"max {p.value.max():.3f} at x = {p.x[p.value.idxmax()]:.3f}")
