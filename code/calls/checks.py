#!/usr/bin/env python3
"""Two robustness tables quoted in Methods S1, from the mapper outputs in results/pericen/.

data/supporting/pericentromere_ltr_proxy_check.tsv
    A. thaliana, v2 calls with the LTR term from LTR elements only (results/pericen/athaliana/v2)
    vs all classified TEs counted as LTRs (results/pericen/athaliana_allTE_as_LTR/v2): per chromosome,
    interval breadth, contrast (Cohen's d) and the Jaccard index of the two intervals.
data/supporting/rosa_pericentromere_by_class.tsv
    Rosa canina v2 calls split by chromosome class: CANR4-type (subgenomes S2, R3) and ATHILA-type
    (S1_h1, S1_h2, R4); subgenome of each accession from data/supporting/rcanina_chromosomes.tsv.
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "pericen"

# LTR-only vs all-TE-as-LTR, A. thaliana
a = pd.read_csv(RES / "athaliana/v2/athaliana.fa_genome_metadata.csv").set_index("chromosome.name")
b = pd.read_csv(RES / "athaliana_allTE_as_LTR/v2/athaliana.fa_genome_metadata.csv").set_index("chromosome.name")
rows = []
for ch in a.index:
    s1, e1 = a.loc[ch, "pericentromere_start"], a.loc[ch, "pericentromere_end"]
    s2, e2 = b.loc[ch, "pericentromere_start"], b.loc[ch, "pericentromere_end"]
    rows.append(dict(chromosome=ch, ltr_only_frac=(e1 - s1) / a.loc[ch, "size"], all_te_frac=(e2 - s2) / b.loc[ch, "size"],
                     ltr_only_d=a.loc[ch, "pericentromere_contrast"], all_te_d=b.loc[ch, "pericentromere_contrast"],
                     jaccard=max(0, min(e1, e2) - max(s1, s2)) / (max(e1, e2) - min(s1, s2))))
t = pd.DataFrame(rows)
t.to_csv(ROOT / "data/supporting/pericentromere_ltr_proxy_check.tsv", sep="\t", index=False, float_format="%.4g")
print(f"A. thaliana LTR proxy check: median Jaccard {t.jaccard.median():.2f}")

# Rosa canina by chromosome class
c = pd.read_csv(ROOT / "data/pericentromere_calls.tsv", sep="\t", dtype={"chromosome": str})
r = c[(c.version == "v2") & (c.species == "rcanina")]
mp = pd.read_csv(ROOT / "data/supporting/rcanina_chromosomes.tsv", sep="\t", dtype=str)
r = r.merge(mp[["accession", "subgenome"]], left_on="chromosome", right_on="accession", how="left")
r["class"] = r.subgenome.map(lambda s: "CANR4-type (S2,R3)" if s in ("S2", "R3") else "ATHILA-type (S1_h1,S1_h2,R4)")
r[["chromosome", "subgenome", "class", "mode", "peri_frac", "contrast"]].to_csv(
    ROOT / "data/supporting/rosa_pericentromere_by_class.tsv", sep="\t", index=False, float_format="%.4g")
print(r.groupby("class").agg(n=("chromosome", "size"), breadth=("peri_frac", "median"), d=("contrast", "median")).round(2))
