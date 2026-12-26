"""Chapter 41 shared inputs and the snapshot reader.

Chapter 41 is a PROCESS chapter. Its numbers come from three places:
  * teaching values (register group ch41, tag c, A-800 ... A-819), read by name;
  * values other chapters PUBLISH (companion/chNN/expected/handover.json), read by
    key name and never retyped (Chapters 37, 38, 39);
  * the book's OWN files, read as data and FROZEN in snapshot.json on SNAPSHOT:
    the coverage map (requirements to sections), the hand-over files (producers
    and consumers), the reader-review files (defects by where they sit).
The book keeps growing while it is written, so every count that comes from its own
files is printed with the day it was read and is quoted in prose only as a snapshot.
The IAEA and DOE documents of refs/ch41.bib were read in part; the five
comparator standards of the codes lesson were not opened (U-400 ... U-409)."""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402
import model as m  # noqa: E402  (companion/ch41/model.py)

RETRIEVED = "2026-12-03"
SNAPSHOT = RETRIEVED
SNAP_FILE = os.path.join(HERE, "snapshot.json")
_SNAP: dict = {}


def snap() -> dict:
    if not _SNAP:
        with open(SNAP_FILE, encoding="utf-8") as fh:
            _SNAP.update(json.load(fh))
    return _SNAP


def reg(path: str):
    return data.reg("ch41." + path)


def hv(ch: int, key: str) -> float:
    """A value another chapter publishes, read by name."""
    f = os.path.join(ROOT, "companion", f"ch{ch:02d}", "expected", "handover.json")
    with open(f, encoding="utf-8") as fh:
        d = json.load(fh)
    v = d[key]
    return float(v["value"] if isinstance(v, dict) else v)


def header(r: Report, what: str) -> None:
    r.line(what)
    r.line(f"book files read {SNAPSHOT} (counts are of that day)")
