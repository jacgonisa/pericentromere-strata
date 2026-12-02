#!/usr/bin/env python3
"""Per-window soft-mask (lowercase) fraction = repeat/TE density track.
Fast: fetches each window via faidx and counts lowercase bytes with numpy.
Scales to multi-Gb genomes (one O(genome) pass at C speed).

Usage: softmask_windows.py genome.fa windows.bed > tecov.bed   (BED3 + fraction)
"""
import sys
import numpy as np
import pysam

def main():
    fa = pysam.FastaFile(sys.argv[1])
    refs = set(fa.references)
    for line in open(sys.argv[2]):
        c, s, e = line.split()[:3]
        s, e = int(s), int(e)
        if c not in refs or e <= s:
            print(f"{c}\t{s}\t{e}\t0")
            continue
        seq = fa.fetch(c, s, e)
        if not seq:
            print(f"{c}\t{s}\t{e}\t0")
            continue
        a = np.frombuffer(seq.encode("ascii", "ignore"), dtype=np.uint8)
        lower = int(((a >= 97) & (a <= 122)).sum())
        n = a.size
        print(f"{c}\t{s}\t{e}\t{lower / n:.6f}")

if __name__ == "__main__":
    main()
