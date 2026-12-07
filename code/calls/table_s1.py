#!/usr/bin/env python3
"""Table S1: per-species pericentromere calls (v2) with run settings and the v1 check.
Joins code/calls/species.tsv, data/supporting/pericentromere_summary.tsv and
data/pericentromere_species_metrics.tsv -> data/Table_S1.tsv."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
LABEL = {
    "athaliana": "Arabidopsis thaliana", "alyrata": "Arabidopsis lyrata", "brapa": "Brassica rapa",
    "rcanina": "Rosa canina", "zjujuba": "Ziziphus jujuba", "stuberosum_t2t": "Solanum tuberosum",
    "slycopersicum": "Solanum lycopersicum", "bdistachyon": "Brachypodium distachyon",
    "taestivum": "Triticum aestivum", "oaustraliensis": "Oryza australiensis", "osativa": "Oryza sativa",
    "zmays_t2t": "Zea mays", "afimbriata": "Aristolochia fimbriata", "ppatens": "Physcomitrium patens",
    "mpolymorpha": "Marchantia polymorpha", "anthoceros_agrestis": "Anthoceros agrestis",
    "creinhardtii": "Chlamydomonas reinhardtii", "chlorella_sorokiniana": "Chlorella sorokiniana",
    "luzula": "Luzula sylvatica",
}
# how the centromere interval in data/centromeres/ was placed (code/tracks/README.md);
# "approx." marks the genomes drawn with open symbols in Fig. 3b
SAT, CENH3, PUB = "centromeric-satellite peak", "CENH3 ChIP-seq peak", "published coordinates"
CEN_SOURCE = {
    "athaliana": SAT, "alyrata": SAT, "brapa": SAT, "osativa": SAT, "zmays_t2t": SAT, "bdistachyon": SAT + " (matches CENH3 ChIP-seq)",
    "rcanina": SAT + " (approx. on ATHILA-type chromosomes)",
    "taestivum": PUB + " (CENH3 ChIP-seq; CS-IAAS, Nature Genetics 2025)", "afimbriata": PUB,
    "slycopersicum": CENH3, "oaustraliensis": CENH3, "creinhardtii": CENH3, "chlorella_sorokiniana": CENH3,
    "zjujuba": CENH3 + " (Dongzao reads, GSA CRA037441; 12 of 12 chromosomes)",
    "ppatens": CENH3 + " (GSA CRA010943/44 IP, CRA010946/47 input; 26 of 27 chromosomes)",
    "mpolymorpha": "181/165-bp satellite arrays (CentroMiner; Hi-C centromere clustering, low mCHG)",
    "stuberosum_t2t": CENH3 + " (HuaShu4 reads on Desiree hap2; 9 of 12 chromosomes, 1-3 have no peak)",
    "anthoceros_agrestis": "chromosome midpoint (approx.)", "luzula": "none (holocentric)",
}
cfg = pd.read_csv(ROOT / "code/calls/species.tsv", sep="\t", usecols=range(5))
s = pd.read_csv(ROOT / "data/supporting/pericentromere_summary.tsv", sep="\t").rename(columns={"mode": "mode_called"})
m = pd.read_csv(ROOT / "data/pericentromere_species_metrics.tsv", sep="\t")
t = cfg.merge(s, left_on="sp", right_on="species", how="left").merge(
    m[["species", "x_peri_median", "core_sat_share"]], on="species", how="left")
te = t.te.str.replace(r"^gff:.*\|Class=RL$", "RepeatMasker RL* classes", regex=True) \
         .str.replace(r"^gff:.*\|classification=\(LTR\|LINE\)$", "classified (EDTA), LTR + LINE", regex=True) \
         .str.replace(r"^gff:.*", "classified (EDTA)", regex=True) \
         .str.replace("softmask", "soft-mask proxy").str.replace("none", "none")
out = pd.DataFrame({
    "Species": t.sp.map(LABEL),
    "Mode": t["mode"],
    "Centromere interval": t.sp.map(CEN_SOURCE),
    "Centromeric satellite (period band, bp)": t.censat.str.replace(",", "; "),
    "LTR term": te,
    "Chromosomes called": t.n_called.astype("Int64").astype(str) + "/" + t.n_chr.astype("Int64").astype(str),
    "Breadth, median (IQR)": t.apply(lambda r: f"{r.peri_frac_median:.2f} ({r.peri_frac_q1:.2f}-{r.peri_frac_q3:.2f})"
                                     if pd.notna(r.peri_frac_median) else "n.d.", axis=1),
    "Contrast d, median": t.contrast_median.round(2),
    "Folded boundary": t.x_peri_median.round(2),
    "Core satellite share": t.core_sat_share.round(2),
    "v1 breadth, median": t.peri_frac_v1_median.round(2),
    "v1-v2 Jaccard, median": t.v1_v2_jaccard_median.round(2),
})
(ROOT / "data").mkdir(parents=True, exist_ok=True)
out.to_csv(ROOT / "data/Table_S1.tsv", sep="\t", index=False)
print(out.to_string(index=False))
