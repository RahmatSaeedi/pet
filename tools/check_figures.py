#!/usr/bin/env python3
"""Audit: is any figure's `.svg` newer than the `.pdf` the build actually uses?

    python tools/check_figures.py          # whole diagrams/ directory
    python tools/check_figures.py ch30     # one chapter's figures

Why this exists (2026-12-03, volume 6). Every volume build prints a batch of

    WARNING ... Skipping SVG conversion for diagrams/ch30-map.svg
    because output file already exists: diagrams/ch30-map.pdf

and then silently uses the `.pdf`. That is normally right -- this book's
figures are authored as LaTeX/TikZ and built to PDF by
`tools/build_diagrams.py`, so the PDF is the real figure and the SVG is a
by-product. But the warning says nothing about WHICH file is newer. If a
figure's data changed and only the SVG was regenerated, the built book keeps
the old picture, the build stays green, and the only trace is a warning that
looks identical to the 45 harmless ones beside it.

That is the same shape as "no overflow reported" and "check_numbers: 0 flags":
a message that is silent about the thing you actually need to know. So measure
it instead of reading the warning.

Exit status is 1 if any PDF is older than its SVG, so it can gate a build.
It also checks that an SVG HAS DRAWING CONTENT (D-973). Chapter 38's
review found `diagrams/ch38-map.svg` was a 463-byte stub -- one
`clipPath` and an empty `<g>` -- so the chapter map rendered BLANK in
HTML and EPUB while the `.tex` and `.pdf` were both fine. This tool
reported 0 stale, truthfully: the stub and its PDF were written in the
same second, and a timestamp comparison cannot see an empty file. Two of
Chapter 37's figures had the same fault, found in a live chapter.

A PDF draft proves nothing here, which is how it went unnoticed: the PDF
is built from the `.tex` and is correct, and only the HTML/EPUB path
shows the blank. Exit is 1 on a stale PDF OR an empty SVG.

Volume 6's first run: 370 pairs, 0 stale.
"""
from __future__ import annotations

import glob
import io
import os
import re
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# a filesystem copy can leave a one-second skew; only a real edit is a fault
SKEW_S = 1.0

# An SVG with no drawing elements is a stub that renders blank (D-973).
# MEASURED over all 438 SVGs before choosing the threshold, as D-923's
# blast-radius rule requires: the three stubs hold exactly ONE element
# (their own clip path) and the next-smallest legitimate figure holds
# TWENTY-SEVEN. Median 182, maximum 11,305. So 2 separates them with a
# 25-element margin and no false positive is reachable without the figure
# pipeline changing drastically -- which matters because a gate that cries
# wolf gets ignored (D-927) and a false positive in a merge gate is a real
# defect (D-963).
DRAW = re.compile(
    "<(?:path|text|rect|line|circle|polygon|polyline|ellipse|image|use)[ />]")
MIN_DRAW = 2


def drawing_elements(path: str) -> int:
    """How many things does this SVG actually draw?"""
    try:
        with io.open(path, encoding="utf-8", errors="replace") as fh:
            return len(DRAW.findall(fh.read()))
    except OSError:
        return 0


def when(ts: float) -> str:
    return time.strftime("%Y-%m-%d %H:%M", time.localtime(ts))


def svg_width_pt(path: str) -> float:
    """The drawing width in points, from the svg header."""
    try:
        head = io.open(path, encoding='utf-8', errors='replace').read(4000)
    except OSError:
        return 0.0
    m = re.search(r'width="([0-9.]+)pt"', head)
    if not m:
        m = re.search(r'width="([0-9.]+)"', head)
    return float(m.group(1)) if m else 0.0

def main() -> int:
    pat = sys.argv[1] if len(sys.argv) > 1 else ""
    glb = os.path.join(ROOT, "diagrams", f"*{pat}*.svg" if pat else "*.svg")

    pairs, orphans = [], []
    for svg in sorted(glob.glob(glb)):
        pdf = svg[:-4] + ".pdf"
        if os.path.exists(pdf):
            pairs.append((svg, pdf, os.path.getmtime(svg),
                          os.path.getmtime(pdf)))
        else:
            orphans.append(svg)

    stale = [p for p in pairs if p[2] > p[3] + SKEW_S]
    empty = [s for s in [p[0] for p in pairs] + orphans
             if drawing_elements(s) < MIN_DRAW]

    print(f"figures: {len(pairs)} svg/pdf pair(s)"
          + (f" matching {pat!r}" if pat else ""))
    if orphans:
        print(f"  {len(orphans)} svg with no pdf beside it "
              "(the build converts these itself, which is fine):")
        for s in orphans[:8]:
            print(f"      {os.path.relpath(s, ROOT)}")
        if len(orphans) > 8:
            print(f"      ... and {len(orphans) - 8} more")

    print("\n== svg NEWER than the pdf the build uses")
    if not stale:
        print("  none")
    for svg, pdf, ts, tp in stale:
        print(f"  {os.path.relpath(svg, ROOT)}: svg {when(ts)}, "
              f"pdf {when(tp)} -- the book is carrying the OLD picture; "
              f"rebuild with tools/build_diagrams.py "
              f"{os.path.basename(svg)[:-4]}")

    print("\n== svg with no drawing content (renders BLANK in html/epub)")
    if not empty:
        print("  none")
    for svg in empty:
        print(f"  {os.path.relpath(svg, ROOT)}: "
              f"{drawing_elements(svg)} drawing element(s), "
              f"{os.path.getsize(svg)} bytes -- the .tex and .pdf may "
              f"be fine, so a PDF draft will NOT show this; "
              f"regenerate the svg")

    # Type size, not width: a wide figure is scaled into the text column
    # and its type shrinks with it. ch54's review-2 measured that a 460 pt
    # width trigger flags 29 of 57 maps and only 3 are real, so the width
    # is the wrong measure (D-927: a gate that cries wolf gets ignored).
    COLUMN_PT = 385.5     # the 136 mm text column
    FOOTNOTE_PT = 9.0     # footnotesize at scrreport's 11 pt default
    FLOOR_PT = 6.0        # practical floor for print legibility
    small = []
    for svg in sorted(glob.glob(glb)):
        w = svg_width_pt(svg)
        if not w:
            continue
        pt = FOOTNOTE_PT * min(1.0, COLUMN_PT / w)
        if pt < FLOOR_PT:
            small.append((pt, w, svg))

    print('')
    print('== figures whose type scales below 6 pt on the page'
          ' (warning, not an error)')
    if not small:
        print('  none')
    for pt, w, svg in sorted(small):
        print(f'  {os.path.relpath(svg, ROOT)}: {w:.0f} pt wide ->'
              f' footnotesize lands at {pt:.1f} pt in the'
              f' {COLUMN_PT:.0f} pt column -- set a smaller font in the'
              f' tikzpicture, or width= on the include')
    # A crop box in the wrong corner gives a figure that prints as white space
    # (ch37-way, 2026-12-24): right file, right date, no error anywhere.
    blank = []
    try:
        import pymupdf as fitz
        for svg in sorted(glob.glob(glb)):
            pdf = svg[:-4] + ".pdf"
            if not os.path.exists(pdf):
                continue
            with fitz.open(pdf) as doc:
                px = doc[0].get_pixmap(matrix=fitz.Matrix(0.6, 0.6),
                                       colorspace=fitz.csGRAY)
                if min(px.samples) > 200:
                    blank.append(pdf)
    except ImportError:
        print("  (PyMuPDF missing: blank figures not checked)")
    print("")
    print("== figures that print as white space")
    for pdf in blank:
        print(f"  {os.path.relpath(pdf, ROOT)}: no ink inside the crop box -- "
              f"build it again")
    if not blank:
        print("  none")

    print(f"\ncheck_figures: {len(stale)} stale figure pdf(s), "
          f"{len(empty)} empty svg(s), {len(blank)} blank figure(s)")
    return 1 if (stale or empty or blank) else 0


if __name__ == "__main__":
    sys.exit(main())
