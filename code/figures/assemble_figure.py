#!/usr/bin/env python3
"""Assemble a multi-panel figure from standalone panel SVGs, at TRUE size (no scaling), for viewing and
for checking the page budget. Each panel is inlined as a nested <svg>, so 7 pt text stays 7 pt and the
result opens in Illustrator as editable vectors. Panel labels ((a), (b): 8 pt bold lowercase Arial, New Phytologist style) sit in a 3.2 mm
strip above each panel; rows are 1.5 mm apart; panels in a row are 5 mm apart (shrunk to fit 169 mm).

    python3 assemble_figure.py layout.json out_prefix
layout.json:
    {"panels_dir": "figures/figure2/panels",
     "rows": [[["a", "Fig2a.svg"]],
              [["b", "Fig2b.svg"], ["c", "Fig2c.svg"]],
              [["", "Fig2c_part2.svg"]]]}          # "" = second part of the panel above, no letter
writes out_prefix.svg/.pdf/.png and prints the final size; compare the height with the page budget
(New Phytologist working limit: <= 220 mm with the legend below).

Gotchas this handles:
  - a nested <svg> whose width is "518pt" is read as px by cairosvg/browsers -> panel 1.33x too big and
    clipped; width/height are rewritten unitless (= pt, the parent's user unit).
  - ids (clip paths, images) are prefixed per panel so panels cannot collide.
"""
import json
import re
import sys
from pathlib import Path

import cairosvg

PT_PER_MM = 72 / 25.4
LAB, GAP, COLGAP, MAXW = 3.2, 1.5, 5.0, 169.0   # New Phytologist double column


def size_pt(svg_text):
    tag = re.search(r"<svg\b[^>]*>", svg_text).group(0)

    def dim(name):
        m = re.search(rf'\b{name}=[\'"]([\d.]+)\s*([a-z]*)[\'"]', tag)
        v, unit = float(m.group(1)), m.group(2)
        return v * {"pt": 1, "": 1, "px": 0.75, "mm": PT_PER_MM, "in": 72}[unit]
    return dim("width"), dim("height")


def inline(svg_text, prefix, x_pt, y_pt):
    s = re.sub(r"<\?xml[^>]*\?>|<!DOCTYPE[^>]*>", "", svg_text)
    s = re.sub(r"<!--.*?-->", "", s, flags=re.S)
    s = re.sub(r"""\bid=(['"])""", rf"id=\1{prefix}", s)
    s = re.sub(r"url\(#", f"url(#{prefix}", s)
    s = re.sub(r"""(href=)(['"])#""", rf"\1\2#{prefix}", s)
    w, h = size_pt(s)
    tag = re.search(r"<svg\b[^>]*>", s).group(0)
    new = re.sub(r"""\s(width|height)=(['"])[^'"]*\2""", "", tag)
    new = new.replace("<svg", f'<svg x="{x_pt:.2f}" y="{y_pt:.2f}" width="{w:.2f}" height="{h:.2f}"', 1)
    return s.replace(tag, new, 1).strip()


def main(layout_file, out):
    L = json.load(open(layout_file))
    pdir = Path(L["panels_dir"])
    parts, y, width = [], 0.0, 0.0
    for r, row in enumerate(L["rows"]):
        txts = [(pdir / name).read_text() for _, name in row]
        ws = [size_pt(t)[0] for t in txts]
        gap = COLGAP * PT_PER_MM
        if len(row) > 1:
            gap = max(0.0, min(gap, (MAXW * PT_PER_MM - sum(ws)) / (len(row) - 1)))
        x, row_h = 0.0, 0.0
        for k, ((ch, _), txt) in enumerate(zip(row, txts)):
            w, h = size_pt(txt)
            if ch:
                parts.append(f'<text x="{x:.2f}" y="{y + 2.4 * PT_PER_MM:.2f}" font-family="Arial" font-size="8" '
                             f'font-weight="bold" fill="#000">({ch})</text>')
            parts.append(inline(txt, f"p{r}_{k}_", x, y + LAB * PT_PER_MM))
            x += w + gap
            row_h = max(row_h, h)
        width = max(width, x - gap)
        y += (LAB + GAP) * PT_PER_MM + row_h
    height = y - GAP * PT_PER_MM
    svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" '
           f'xmlns:xlink="http://www.w3.org/1999/xlink" width="{width:.2f}pt" height="{height:.2f}pt" '
           f'viewBox="0 0 {width:.2f} {height:.2f}">\n<rect width="100%" height="100%" fill="#fff"/>\n'
           + "\n".join(parts) + "\n</svg>\n")
    Path(out + ".svg").write_text(svg)
    cairosvg.svg2pdf(bytestring=svg.encode(), write_to=out + ".pdf")
    cairosvg.svg2png(bytestring=svg.encode(), write_to=out + ".png", scale=300 / 72)
    print(f"{out}.svg  {width / PT_PER_MM:.1f} x {height / PT_PER_MM:.1f} mm")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
