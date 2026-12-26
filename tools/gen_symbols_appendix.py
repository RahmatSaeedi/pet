#!/usr/bin/env python
"""Appendix B: take the table of symbols of a chapter from the chapter itself.

Every rewritten chapter from 26 on carries its own table of symbols in its map section
(`_NN-b-map.qmd`). Appendix B used to hold a second, hand-kept copy, which grew stale with
every rewrite. This program replaces the table of the section `{#sec-app-b-chNN}` by the
chapter's own table, so there is one source.

    python tools/gen_symbols_appendix.py            report only
    python tools/gen_symbols_appendix.py --write    write the appendix
    python tools/gen_symbols_appendix.py --write 60 64
Not during a render of the appendices."""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
APP = ROOT / "appendices" / "B-symbols-units.qmd"
FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")
HEAD = re.compile(r"^\|\s*(\*\*)?نماد")
FIRST = 26


def chapter_table(n):
    """(rows of the table as list of lines, column widths) or None"""
    f = ROOT / "chapters" / f"{n:02d}" / f"_{n:02d}-b-map.qmd"
    if not f.exists():
        return None
    lines = f.read_text(encoding="utf-8").splitlines()
    for i, l in enumerate(lines):
        if HEAD.match(l):
            j = i
            while j < len(lines) and lines[j].startswith("|"):
                j += 1
            cap = next((x for x in lines[j:j + 3] if re.match(r"^(Table)?:\s", x)), "")
            w = re.search(r'tbl-colwidths="[^"]*"', cap)
            return lines[i:j], (" " + w.group(0) if w else "")
    return None


def main():
    args = sys.argv[1:]
    write = "--write" in args
    only = {int(a) for a in args if a.isdigit()}
    raw = APP.read_bytes().decode("utf-8")
    nl = "\r\n" if "\r\n" in raw else "\n"
    lines = raw.replace("\r\n", "\n").split("\n")
    done = same = 0
    for n in range(FIRST, 74):
        if only and n not in only:
            continue
        got = chapter_table(n)
        at = [i for i, l in enumerate(lines) if l.startswith("## ") and f"{{#sec-app-b-ch{n:02d}}}" in l]
        if not got or len(at) != 1:
            print(f"{n}: {'no table in the map section' if not got else f'{len(at)} sections in the appendix'}, left alone")
            continue
        rows, width = got
        a = at[0]
        b = next((i for i in range(a + 1, len(lines)) if re.match(r"^##? ", lines[i])), len(lines))
        old = lines[a + 1:b]
        other = [l for l in old if l.strip() and not l.startswith("|") and not re.match(r"^(Table)?:\s", l)]
        new = [""] + rows + ["", f": نمادهای فصل {str(n).translate(FA)}. {{#tbl-app-b-ch{n:02d}{width}}}", ""]
        if old == new:
            same += 1
            continue
        done += 1
        note = f"; {len(other)} line(s) of other text would go: {other[0][:70]}" if other else ""
        print(f"{n}: {sum(l.startswith('|') for l in old) - 2} -> {len(rows) - 2} rows{note}")
        lines[a + 1:b] = new
    if write and done:
        APP.write_bytes(nl.join(lines).encode("utf-8"))
    print(f"{done} section(s) {'written' if write else 'would change'}, {same} already equal")


if __name__ == "__main__":
    main()
