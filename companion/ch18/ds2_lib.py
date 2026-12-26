"""DS-II helpers: load other chapters' programs BY NAME and read their
printed outputs BY NAME.

Design studio DS-II (CDR section 2, reactor physics basis) computes almost
nothing new: it gathers the numbers that Chapters 6-18 own. Two ways are
used, both by name so that a change in an owner chapter reaches the CDR on
the next run:

* call a cheap function of the owner chapter through
  `homayoun.chapters.load(NN, "program")` (never a plain `import model`);
* read one named line of an owner chapter's printed output
  (`companion/chNN/expected/<name>.txt`) when the program behind it is slow
  (2-D models, Monte Carlo) - the same rule Chapters 15 and 18 use.
"""
from __future__ import annotations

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


def _path(chapter: int, name: str) -> str:
    return os.path.join(ROOT, "companion", f"ch{chapter:02d}", "expected",
                        name + ".txt")


def read_kv(chapter: int, name: str, key: str, field: int = 0,
            after: str = "") -> float:
    """Number after the dotted leader of the line that starts with `key`
    in companion/chNN/expected/<name>.txt (field-th number on that line);
    `after`: look only below the line that starts with it."""
    seen = not after
    with open(_path(chapter, name), encoding="utf-8") as fh:
        for line in fh:
            if not seen:
                seen = line.startswith(after)
                continue
            if line.startswith(key):
                rest = line[len(key):]
                m = re.search(r"\.{2,}\s*(.*)$", rest)
                if m:
                    nums = re.findall(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?",
                                      m.group(1))
                    return float(nums[field])
    raise KeyError(f"{key!r} not found in ch{chapter:02d}/{name}")


def read_row(chapter: int, name: str, first: str) -> list[str]:
    """Cells (split on 2+ spaces) of the first table row whose first cell is
    `first`, in companion/chNN/expected/<name>.txt."""
    with open(_path(chapter, name), encoding="utf-8") as fh:
        for line in fh:
            cells = re.split(r"\s{2,}", line.strip())
            if cells and cells[0] == first:
                return cells
    raise KeyError(f"row {first!r} not found in ch{chapter:02d}/{name}")


def read_ho(chapter: int, key: str) -> float:
    """Value of one key of companion/chNN/expected/handover.json."""
    path = os.path.join(ROOT, "companion", f"ch{chapter:02d}", "expected",
                        "handover.json")
    with open(path, encoding="utf-8") as fh:
        return float(json.load(fh)[key]["value"])


def ltr(text) -> str:
    return f"[{text}]{{.ltr}}"


def fa(n) -> str:
    """Persian digits for counters in generated tables."""
    return str(n).translate(FA)


def sci(x: float, digits: int = 3) -> str:
    """1.234e+14 -> $1.234\\times10^{14}$ (math, for generated tables)."""
    m, e = f"{x:.{digits}e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def write_fragment(rel_path: str, text: str) -> str:
    path = os.path.join(ROOT, rel_path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path
