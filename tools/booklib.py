"""Shared helpers for the book's own checkers and drafts (check_coverage.py,
lint_chapter.py, draft.py).

File layout they assume (written by tools/gen_stubs.py):
    chapters/NN-slug.qmd          a chapter; long chapters include section files
    chapters/NN/_NN-x-name.qmd    its section files (the leading _ keeps Quarto
                                  from rendering them as pages of their own)
    appendices/X-slug.qmd         an appendix
"""
from __future__ import annotations

import glob
import os
import re
import sys

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

LABEL_RE = re.compile(r"\{#((?:sec|fig|tbl|eq|exm|exr|thm|def|lst)-[A-Za-z0-9_-]+)")
FENCE_RE = re.compile(r"^\s*(```+|~~~+)")


def load_outline() -> dict:
    with open(os.path.join(ROOT, "outline", "chapters.yml"), encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def chapters(outline: dict | None = None) -> list[dict]:
    """Every chapter of the outline: a flat `chapters:` list, `parts:`, or both."""
    outline = outline or load_outline()
    out = list(outline.get("chapters") or [])
    for part in outline.get("parts") or []:
        out += part.get("chapters") or []
    return out


def appendices(outline: dict | None = None) -> list[dict]:
    outline = outline or load_outline()
    return list(outline.get("appendices") or [])


def chapter_files(ch: dict) -> list[str]:
    """The chapter's main .qmd followed by its included section files."""
    n = int(ch["n"])
    main = os.path.join(ROOT, "chapters", f"{n:02d}-{ch['slug']}.qmd")
    parts = sorted(glob.glob(os.path.join(ROOT, "chapters", f"{n:02d}", "_*.qmd")))
    return [main] + parts


def appendix_files(outline: dict | None = None) -> list[str]:
    """Each appendix's main .qmd AND the fragments it includes.

    The fragments were missing until 2026-12-03, and the omission was wide:
    48 .qmd files live under `appendices/` and this returned 13. **Appendix G
    alone holds 35 generated `_G-chNN.qmd` files, one per chapter, carrying
    every exercise answer a reader checks their work against** -- and because
    `all_source_files()` is built on this function, those files were outside
    the book-wide lint AND outside the duplicate-label check. D-941 fixed 32
    errors in the appendices by running `lint_chapter.py` with no argument;
    this is the same blind spot one level down, inside D-941's own fix.

    Found when a control-character check added to `lint_chapter.py` reported
    zero while a literal TAB sat in `appendices/G/_G-ch32.qmd:31`.
    """
    files = [os.path.join(ROOT, "appendices", f"{a['id']}-{a['slug']}.qmd")
             for a in appendices(outline)]
    files += sorted(glob.glob(os.path.join(ROOT, "appendices", "*", "*.qmd")))
    return files


def all_source_files(outline: dict | None = None) -> list[str]:
    outline = outline or load_outline()
    files = [os.path.join(ROOT, "index.qmd")]
    for ch in chapters(outline):
        files += chapter_files(ch)
    files += appendix_files(outline)
    return [f for f in files if os.path.exists(f)]


def read(path: str) -> str:
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def prose_lines(text: str):
    """Yield (line_number, line) for lines outside fenced code blocks and HTML comments."""
    in_fence, fence, in_comment = False, "", False
    for number, line in enumerate(text.splitlines(), 1):
        m = FENCE_RE.match(line)
        if m and not in_comment:
            mark = m.group(1)[0] * 3
            if not in_fence:
                in_fence, fence = True, mark
            elif mark == fence:
                in_fence = False
            continue
        if in_fence:
            continue
        if in_comment:
            if "-->" in line:
                in_comment = False
            continue
        if "<!--" in line and "-->" not in line:
            in_comment = True
            continue
        yield number, line


def labels_in(path: str) -> list[tuple[str, int]]:
    """Every {#sec-..}/{#fig-..}/... label defined in a file, with its line number.

    A figure is included twice (an .svg branch for html/epub and a .pdf branch
    for the PDF) with the same label, so a fig- label repeated inside ONE file
    counts once; the same label in two files is still a duplicate.
    """
    out, seen_fig = [], set()
    for number, line in prose_lines(read(path)):
        for label in LABEL_RE.findall(line):
            if label.startswith("fig-"):
                if label in seen_fig:
                    continue
                seen_fig.add(label)
            out.append((label, number))
    return out


def inline_math_spans(line: str) -> list[tuple[int, int]]:
    """(start, end) of every inline $...$ on a line, found left to right.

    Skips escaped dollars and display-math delimiters; an unmatched opening
    dollar is ignored.
    """
    spans, i, n = [], 0, len(line)
    while i < n:
        if line[i] == "$" and (i == 0 or line[i - 1] != "\\") and not line.startswith("$$", i):
            j = i + 1
            while j < n:
                if line[j] == "$" and line[j - 1] != "\\":
                    break
                j += 1
            if j >= n:
                break
            spans.append((i, j + 1))
            i = j + 1
        else:
            i += 1
    return spans


def rel(path: str) -> str:
    return os.path.relpath(path, ROOT).replace("\\", "/")


def utf8_console() -> None:
    """The Windows console cannot print Persian unless told to."""
    import sys
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError, ValueError):
            pass
