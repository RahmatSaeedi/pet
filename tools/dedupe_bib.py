#!/usr/bin/env python3
"""Move bibliography keys defined in more than one MERGED chapter bib
(the refs/chNN.bib files listed in _quarto.yml) into refs/common.bib.

    python tools/dedupe_bib.py          # apply
    python tools/dedupe_bib.py --dry    # report only

Keeps the first definition; prints a warning when two definitions differ in
their fields (whitespace ignored) so the coordinator can choose. Keys already
in references.bib or refs/common.bib are removed from chapter bibs. Writers'
unmerged bibs are left alone.
"""
from __future__ import annotations

import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ENTRY = re.compile(r"@(\w+)\s*\{\s*([^,\s]+)\s*,")


def entries(text: str) -> list[tuple[str, int, int]]:
    """(key, start, end) of each @type{key, ...} entry, braces balanced."""
    out = []
    for m in ENTRY.finditer(text):
        depth, i = 0, text.index("{", m.start())
        for j in range(i, len(text)):
            if text[j] == "{":
                depth += 1
            elif text[j] == "}":
                depth -= 1
                if depth == 0:
                    out.append((m.group(2), m.start(), j + 1))
                    break
    return out


def norm(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def main() -> int:
    dry = "--dry" in sys.argv
    q = open(os.path.join(ROOT, "_quarto.yml"), encoding="utf-8").read()
    files = re.findall(r"^  - (refs/ch\d\d\.bib)$", q, flags=re.M)
    common = os.path.join(ROOT, "refs", "common.bib")
    ctext = open(common, encoding="utf-8").read() if os.path.exists(common) else ""
    fixed = {k for k, _, _ in entries(open(os.path.join(ROOT, "references.bib"),
                                            encoding="utf-8").read())}
    fixed |= {k for k, _, _ in entries(ctext)}
    texts = {f: open(os.path.join(ROOT, f), encoding="utf-8").read() for f in files}
    seen: dict[str, list[tuple[str, str]]] = {}
    for f, t in texts.items():
        for k, a, b in entries(t):
            seen.setdefault(k, []).append((f, t[a:b]))
    move = {k: v for k, v in seen.items() if len(v) > 1 or k in fixed}
    for k, v in move.items():
        if len({norm(e) for _, e in v}) > 1:
            print(f"WARNING {k}: definitions differ in {[f for f, _ in v]} (first kept)")
        if k not in fixed:
            ctext += ("\n" if ctext and not ctext.endswith("\n\n") else "") + v[0][1] + "\n"
            fixed.add(k)
        print(f"{k}: -> refs/common.bib (from {', '.join(f for f, _ in v)})")
    if dry or not move:
        return 0
    for f, t in texts.items():
        for k, a, b in sorted(entries(t), key=lambda x: -x[1]):
            if k in move:
                t = t[:a] + t[b:].lstrip("\n")
        with open(os.path.join(ROOT, f), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(t)
    with open(common, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(ctext)
    if "refs/common.bib" not in q:
        q = q.replace("  - references.bib\n", "  - references.bib\n  - refs/common.bib\n", 1)
        with open(os.path.join(ROOT, "_quarto.yml"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(q)
        print("_quarto.yml: refs/common.bib added")
    return 0


if __name__ == "__main__":
    sys.exit(main())
