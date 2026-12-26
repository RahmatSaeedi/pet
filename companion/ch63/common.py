r"""Chapter 63 shared inputs.

Where each input comes from:
  register group da63 (A-1240 ... A-1258): teaching values (tag c) except reviews_read (A-1242, tag b)
  register group ch41.duplicates (A-809, tag c, Chapter 41): the stale-copy probability, read by name
  nuclear data (tag a): the F-18 half-life
  Chapter 32 hand-over: gammaK.F-18 (tag m there); Chapter 34 hand-over: atten.mu_Pb_511keV_total (tag m)
No standard is read; no regulatory value is stored.  Raw strings only."""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT  # noqa: E402
import model as m  # noqa: E402

NL = chr(10)
RET = "2026-12-24"


def out(name: str) -> str:
    return f"companion/ch63/expected/{name}.txt"


def A(name: str):
    return data.reg("da63." + name)


def hv(ch: int, key: str) -> float:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
    v = d[key]
    return float(v["value"] if isinstance(v, dict) else v)


ESC, CAP, REV, CLO, VER = A("escape"), A("capture_demo"), A("reviews_read"), A("closure"), A("verif")
TRC, DOC, BAS, MRG, VAR = A("trace"), A("docs"), A("baseline"), A("merge"), A("variants")
GRF, CHN, EXC, CLS, TOL = A("graph"), A("chain"), A("exchange"), A("clash"), A("tolerance")
ASB, TRN = A("asbuilt"), A("turnover")
OPN, WAL = A("opening"), A("wall")
P41 = data.reg("ch41.duplicates")["p_stale_per_place"]


def lam_per_h(name: str) -> float:
    import math
    return math.log(2.0) / data.half_life(name, "h")


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (D-945)."""
    path = os.path.join(HERE, "expected", "valid.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cur = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            cur = json.load(fh)
    cur.update({k: float(v) for k, v in values.items()})
    with open(path, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)
        fh.write(NL)
