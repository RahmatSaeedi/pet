"""DS-III helpers: read the Part III hand-overs BY NAME.

Design studio DS-III (CDR section 3, thermal-hydraulic and materials basis)
gathers what Chapters 19-24 own. Three ways, all by name, so that a change
in an owner chapter reaches the CDR on the next run:

* the owner's hand-over file (`companion/chNN/expected/handover.json`);
* one named line or table row of an owner's printed output;
* a cheap function of an owner chapter through
  `homayoun.chapters.load(NN, "program")` (never a plain `import model`).
"""
from __future__ import annotations

import contextlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.dirname(HERE) not in sys.path:
    sys.path.insert(0, os.path.dirname(HERE))

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402,F401
from homayoun.report import Report, ROOT  # noqa: E402,F401

R = data.reg
FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")
NUM = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"


@contextlib.contextmanager
def inside(chapter: int):
    """While a function of another chapter RUNS, its own late
    `from common import ...` must find that chapter's files, not the last
    chapter's: put its folder and its plain-named modules in front."""
    folder = os.path.join(ROOT, "companion", f"ch{chapter:02d}")
    own = {}
    for k in ("common", "model"):
        if os.path.exists(os.path.join(folder, k + ".py")):
            own[k] = load(chapter, k)
    saved = {k: sys.modules.get(k) for k in own}
    sys.path.insert(0, folder)
    sys.modules.update(own)
    try:
        yield
    finally:
        sys.path.remove(folder)
        for k, v in saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v


def _path(chapter: int, name: str, ext: str = "txt") -> str:
    return os.path.join(ROOT, "companion", f"ch{chapter:02d}", "expected",
                        f"{name}.{ext}")


def handover(chapter: int, name: str = "handover") -> dict:
    """The owner chapter's hand-over (JSON), as a dict."""
    with open(_path(chapter, name, "json"), encoding="utf-8") as fh:
        return json.load(fh)


def read_kv(chapter: int, name: str, key: str, field: int = 0) -> float:
    """field-th number after the dotted leader of the line starting `key`."""
    with open(_path(chapter, name), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                m = re.search(r"\.{2,}\s*(.*)$", line[len(key):])
                if m:
                    return float(re.findall(NUM, m.group(1))[field])
    raise KeyError(f"{key!r} not found in ch{chapter:02d}/{name}")


def read_row(chapter: int, name: str, first: str) -> list[str]:
    """Cells (split on 2+ spaces) of the first row whose first cell is `first`."""
    with open(_path(chapter, name), encoding="utf-8") as fh:
        for line in fh:
            cells = re.split(r"\s{2,}", line.strip())
            if cells and cells[0] == first:
                return cells
    raise KeyError(f"row {first!r} not found in ch{chapter:02d}/{name}")


def read_cols(chapter: int, name: str, first: str) -> list[float]:
    """Numbers of the first row whose label (text before the first number
    cell) equals `first`; whitespace-split, label may have several words."""
    n = len(first.split())
    with open(_path(chapter, name), encoding="utf-8") as fh:
        for line in fh:
            parts = line.split()
            if parts[:n] == first.split() and len(parts) > n:
                try:
                    return [float(x) for x in parts[n:]]
                except ValueError:
                    continue
    raise KeyError(f"row {first!r} not found in ch{chapter:02d}/{name}")


def pct_of(a: float, base: float) -> float:
    """(a - base)/base in percent: the percentage base is `base` (D-915)."""
    return 100.0 * (a - base) / base


def ltr(text) -> str:
    return f"[{text}]{{.ltr}}"


def fa(n) -> str:
    return str(n).translate(FA)


def sci(x: float, digits: int = 3) -> str:
    m, e = f"{x:.{digits}e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def write_fragment(rel_path: str, text: str) -> str:
    path = os.path.join(ROOT, rel_path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path
