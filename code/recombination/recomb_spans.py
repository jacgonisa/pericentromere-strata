#!/usr/bin/env python3
"""Marker span per chromosome for the genotype-based crossover datasets: results/recombination/<genome>/span.bed
(chrom, start, end, n_markers; 0-based half-open, our assembly), from the first to the last marker placed on that
chromosome. Crossovers can only be seen between markers, so scripts/recomb_profile.py treats windows outside the span,
and chromosomes without markers, as missing rather than as zero density. The moss map's 194 markers cover part of 22 of 27
chromosomes; counting the uncovered rest as crossover-free had distorted its profile.
  usage: scripts/recomb_spans.py [GENOME ...]   (default: all marker datasets below)
Crossover lists from sequencing (A. thaliana, tomato, rice, Chlamydomonas) and rate maps (Marchantia) see the whole
chromosome and get no span.
"""
import sys
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[1]
O = R / "results/recombination"


def markers(g):
    f = O / g / ("markers_used.tsv" if g == "ppatens" else "markers_lifted.tsv")
    m = pd.read_csv(f, sep="\t", dtype=str)
    if g == "taestivum":            # kept only on the chromosome the marker was mapped to
        m = m[m.new_chrom == m.chrom].assign(c=lambda d: d.new_chrom, p=lambda d: d.new_pos)
    elif g == "bdistachyon":
        m = m[m.new_chrom == m.chrom.str.replace("Bd", "", regex=False)].assign(c=lambda d: d.new_chrom,
                                                                             p=lambda d: d.new_pos)
    elif g == "zmays_t2t":
        m = m[m.mo17_chrom == m.b73_chrom].assign(c=lambda d: d.mo17_chrom, p=lambda d: d.mo17_pos)
    elif g == "stuberosum_t2t":
        m = m.assign(c=m.chrom, p=m.desiree_pos)
    elif g == "brapa":              # bins: their lifted extent
        m = pd.concat([m.assign(c=m.chrom, p=m.mizuna_lo), m.assign(c=m.chrom, p=m.mizuna_hi)])
    elif g == "ppatens":
        m = m.assign(c=m.chrom, p=m.pos)
    m = m.dropna(subset=["c", "p"])
    m["p"] = pd.to_numeric(m.p, errors="coerce")
    return m.dropna(subset=["p"])[["c", "p"]]


GENOMES = sys.argv[1:] or ["taestivum", "zmays_t2t", "stuberosum_t2t", "brapa", "bdistachyon", "ppatens"]
for g in GENOMES:
    m = markers(g)
    sizes = pd.read_csv(R / "scratch" / g / "chrom.sizes", sep="\t", header=None, names=["c", "L"], dtype={"c": str})
    s = m.groupby("c").p.agg(["min", "max", "size"]).reset_index()
    s = s[s.c.isin(sizes.c)]
    out = pd.DataFrame({"chrom": s.c, "start": (s["min"] - 1).astype(int), "end": s["max"].astype(int),
                        "n_markers": s["size"]})
    out = out.set_index("chrom").loc[[c for c in sizes.c if c in set(out.chrom)]].reset_index()
    out.to_csv(O / g / "span.bed", sep="\t", header=False, index=False)
    L = sizes.set_index("c").L
    cov = (out.end - out.start).sum() / L.sum()
    print(f"{g}: {len(out)} of {len(sizes)} chromosomes with markers; span covers {cov:.1%} of the genome")
