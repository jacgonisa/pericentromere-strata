#!/usr/bin/env python3
"""Bin a bigWig to per-window mean over a BED of windows -> BED3+value (stdout).

Used by epi_track.sh's `bigwig` mode: when an epigenetic track (CENH3, methylation,
a histone mark) is already published as a bigWig ON THE SAME ASSEMBLY we plot, this
turns it into the per-window track in seconds, with no read alignment.

Handles chrom-name mismatches (e.g. "chr1" vs "1") by trying both forms.
  bin_bigwig.py <file.bw> <windows.bed>
"""
import sys
import pyBigWig

bw = pyBigWig.open(sys.argv[1])
have = set(bw.chroms().keys())

def resolve(c):
    if c in have: return c
    for alt in (c.lstrip("chr"), "chr" + c, "Chr" + c):
        if alt in have: return alt
    return None

with open(sys.argv[2]) as fh:
    for line in fh:
        f = line.split()
        if len(f) < 3:
            continue
        c, s, e = f[0], int(f[1]), int(f[2])
        rc = resolve(c)
        v = 0.0
        if rc is not None:
            e2 = min(e, bw.chroms()[rc])
            if e2 > s:
                try:
                    m = bw.stats(rc, s, e2, type="mean")[0]
                    v = m if m is not None else 0.0
                except RuntimeError:
                    v = 0.0
        print(f"{c}\t{s}\t{e}\t{v}")
