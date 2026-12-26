r"""Chapter 72 shared inputs: register group coord72 (A-1420 ... A-1431, tag c) and half-lives from the nuclear data."""
from __future__ import annotations

import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT, Report  # noqa: E402,F401
import model as m  # noqa: E402

RET = "2026-12-24"
F18 = data.half_life("F-18", "min")
C11 = data.half_life("C-11", "min")
ZR89 = data.half_life("Zr-89", "min")


def out(name: str) -> str:
    return f"companion/ch72/expected/{name}.txt"


def A(name: str):
    return data.reg("coord72." + name)


PZ, IF, VE, GR, SU = A("puzzle"), A("interfaces"), A("vendor"), A("growth"), A("supplier")
SI, DA, CR, DE, CO, RE, BA = A("site"), A("days"), A("crew"), A("delivery"), A("copies"), A("readers"), A("band")
SD_GROW = GR["contingency"] / m.Phiinv(GR["confidence"])
DEMAND = [sum(x) for x in zip(CR["tests"], CR["training"], CR["open_items"])]


class Rep(Report):
    """Report that wraps any over-long prose line at 78 columns instead of raising."""

    def line(self, text: str = ""):
        for part in str(text).split("\n"):
            for w in (textwrap.wrap(part, 78, subsequent_indent="  ") if len(part) > 78 else [part]):
                super().line(w)
        return self
