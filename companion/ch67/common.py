r"""Chapter 67 shared inputs.

Where each input comes from:
  register group govern67 (A-1320 ... A-1339, tag c): every teaching value of the chapter.
  Chapter 63's closing factor is READ (companion/ch63/expected/handover.json) only to be compared, never rebuilt.
No framework, standard or regulation value is stored or read.  Nothing here is a security measure.
Raw strings only."""
from __future__ import annotations

import json
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT, Report  # noqa: E402
import model as m  # noqa: E402

RET = "2026-12-24"
NL = chr(10)


def out(name: str) -> str:
    return f"companion/ch67/expected/{name}.txt"


def A(name: str):
    return data.reg("govern67." + name)


GR = A("grading")
CA = A("categ")
SE = A("sets")
AS = A("assurance")
IF = A("interface")
PR = A("priority")
CH = A("change")
EB = A("epbasis")
RO = A("roster")
NO = A("notify")
CV = A("cover")
CL = A("calendar")
LE = A("learn")
OR = A("orgs")
MX = A("matrix")
RL = A("relay")
CM = A("command")
JO = A("joint")
PZ = A("puzzle")
MC = A("mc")

# WE 67-1's repair of the draft table of powers: row 7 the carrier A -> C, row 8 the campus R -> A
MX_FIXED = list(MX["raci"])
MX_FIXED[6] = "CCAIICR"
MX_FIXED[7] = "ACRCICI"

SIG_CAT = math.log(CA["sigma_factor"])
SIG_EB = math.log(EB["sigma_factor"])
ORG = ["campus", "regulator", "municipality", "fire service", "hospital", "carrier", "secretariat"]


def ch63_handover(key: str):
    with open(os.path.join(ROOT, "companion", "ch63", "expected", "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)[key]["value"]


def other_handover(chapter: int, key: str):
    """Value of a key published by another chapter, read by name (never rebuilt here)."""
    with open(os.path.join(ROOT, "companion", f"ch{chapter}", "expected", "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)[key]["value"]


def ch66_ff_unavail(lam: float, T: float, t_test: float) -> float:
    """Chapter 66's own function for the failure-finding unavailability (eq-ch66-ff), loaded from its file."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("ch66_model", os.path.join(COMP, "ch66", "model.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.ff_unavail(lam, T, t_test)


class Rep(Report):
    """Report that wraps any over-long prose line at 78 columns instead of raising."""

    def line(self, text: str = ""):
        for part in str(text).split(NL):
            if len(part) > 78:
                for w in textwrap.wrap(part, 78, subsequent_indent="  "):
                    super().line(w)
            else:
                super().line(part)
        return self
