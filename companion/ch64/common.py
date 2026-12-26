r"""Chapter 64 shared inputs.

Every teaching value comes from the register group build64 (A-1260 ... A-1279, tag c).  Nothing is read from
another chapter's hand-over.  No code, standard or regulation value is stored or read.  Raw strings only."""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT, Report as _Report  # noqa: E402,F401
import model as m  # noqa: E402,F401

RET = "2026-12-24"
NL = chr(10)


class Report(_Report):
    """Report that wraps a prose line over 78 columns."""

    def line(self, text=""):
        import textwrap
        for part in str(text).split(NL):
            for w in (textwrap.wrap(part, 78, subsequent_indent="  ") if len(part) > 78 else [part]):
                super().line(w)
        return self


def out(name: str) -> str:
    return f"companion/ch64/expected/{name}.txt"


def A(name: str):
    return data.reg("build64." + name)


Q, WP, HD, POD, POD2 = A("qual"), A("workpackage"), A("holds"), A("pod"), A("pod2")
SMP, MEAS, CON, TRC, REC = A("sampling"), A("measurement"), A("concrete"), A("traceability"), A("records")
NCR, RW, TO, OV, MC, WEI = A("ncr"), A("rework"), A("turnover"), A("oversight"), A("mc"), A("we_inputs")
OPN, MIX, PAN, DIR = A("opening"), A("mixes"), A("panels"), A("direction")

MU_X = float(math.log(POD["size_median_mm"]))
S_X = POD["size_s_ln"]


def publish(**values) -> None:
    """Merge UNROUNDED values into expected/valid.json (read by the checks and the generated tables)."""
    path = os.path.join(HERE, "expected", "valid.json")
    cur = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            cur = json.load(fh)
    cur.update({k: float(v) for k, v in values.items()})
    with open(path, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)
        fh.write(NL)
