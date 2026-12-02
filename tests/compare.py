#!/usr/bin/env python3
"""Compare rebuilt tables and figures with a reference copy (tests/reproduce.sh)."""
import re, sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageChops

ref, bad = Path(sys.argv[1]), 0
for f in sorted(list(Path("data").glob("*.tsv")) + list(Path("tables").glob("*.tsv"))):
    same = f.read_bytes() == (ref / f).read_bytes()
    bad += not same
    print(f"{'same ' if same else 'DIFF '} {f}")
text = lambda p: re.findall(r">([^<]+)</text>", p.read_text())
for f in sorted(Path("figures").glob("**/*.svg")):
    same = text(f) == text(ref / f)
    bad += not same
    if not same:
        print(f"DIFF  {f} (text)")
for f in sorted(Path("figures").glob("Fig?.png")):
    a, b = Image.open(f).convert("RGB"), Image.open(ref / f).convert("RGB")
    n = -1 if a.size != b.size else int((np.asarray(ImageChops.difference(a, b)).max(axis=2) > 40).sum())
    print(f"{'same ' if n == 0 else 'DIFF '} {f}" + ("" if n == 0 else f" ({'size differs' if n < 0 else f'{n} pixels'})"))
    bad += n != 0
print("all outputs reproduced" if not bad else f"{bad} output(s) differ")
sys.exit(1 if bad else 0)
