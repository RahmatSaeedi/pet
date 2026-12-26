"""Chapter 37 shared inputs: every cross-chapter value read by name.

Kinetics solver: Chapter 12 (D-905: the book's reference solver; Chapter 13
and Chapter 22 build on its matrix). Two-node core, feedback, benchmark
ramps: Chapter 13. Loss-of-flow teaching model with decay heat and flow
reversal: Chapter 22 (D-914b: teaching reference only). Hydraulics: Ch 20;
hot-channel margins: Ch 21. Book dollar: hrr.beta_eff (ANL LEU, 0.007275).
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model as own  # noqa: E402  (companion/ch37/model.py, imported first)
from homayoun.chapters import load  # noqa: E402

m12 = load(12, "model")
m13 = load(13, "model")
c13 = load(13, "common")
c22 = load(22, "common")
m22 = load(22, "model")

P_NOM = float(data.reg("hrr.power")) * 1e6          # W
BETA = float(data.reg("hrr.beta_eff"))               # the book's dollar


def out(name: str) -> str:
    return f"companion/ch37/expected/{name}.txt"


def dollar() -> float:
    return BETA


def kin13():
    return c13.kin()


def handover(ch: int) -> dict:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def ch37(key: str):
    return data.reg(f"ch37.{key}")


def sf(x, n=4):
    return f"{x:.{n}g}"
