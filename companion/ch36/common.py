"""Chapter 36 shared inputs. Data come from the registers; other chapters'
results are read BY NAME from their expected/*.json hand-overs or through
their own modules (loaded with homayoun.chapters.load). Teaching
assumptions live in data/register.d/ch36.yml (A-713 ...). Nothing typed
here is a constant that a data file or an owner chapter holds.

Owners (D-908): fission rate and spent-fuel photon source - Chapter 32;
cumulative yields - Chapter 27; decay-heat ratio - Chapter 22
(we_common.ratio, ENDF/B-VIII.0 summation, D-914); kinetics solver and
inhour - Chapter 12 (D-905); feedback and the ramp transient - Chapter 13;
thermal margins - Chapter 21; reliability functions - Chapter 5;
mu_en/rho of air - Chapter 35 hand-over.
"""
from __future__ import annotations

import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
ROOT = os.path.dirname(COMP)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report  # noqa: E402
import model as m  # noqa: E402  (companion/ch36/model.py)

RETRIEVED = "2026-12-24"
P_NOM = float(data.reg("hrr.power")) * 1e6          # W (benchmark, tag b)


def out(name: str) -> str:
    return f"companion/ch36/expected/{name}.txt"


def a36(key: str):
    """A teaching assumption of this chapter (register group ch36)."""
    return data.reg("ch36." + key)


_H = {}


def hand(ch: int) -> dict:
    if ch not in _H:
        p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
        with open(p, encoding="utf-8") as fh:
            _H[ch] = json.load(fh)
    return _H[ch]


def hv(ch: int, key: str) -> float:
    v = hand(ch)[key]
    return float(v["value"] if isinstance(v, dict) else v)


def text_number(ch: int, fname: str, start: str, k: int = 0) -> float:
    """k-th number on the first line of companion/chNN/expected/fname that
    starts with `start` (the same reading Chapter 22 uses for Chapter 14)."""
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", fname)
    with open(p, encoding="utf-8") as fh:
        for ln in fh:
            if ln.strip().startswith(start.strip()):
                nums = re.findall(r"-?\d+\.?\d*(?:e[+-]?\d+)?",
                                  ln.strip()[len(start.strip()):])
                return float(nums[k])
    raise KeyError(start)


# ------------------------------------------------------------ owners
def ch22():
    return load(22, "we_common")          # ratio(t), energy(t), P0, T1


def ch22_model():
    return load(22, "model")


def ch5():
    return load(5, "model")


def ch12():
    return load(12, "model")


def ch13_model():
    return load(13, "model")


def ch13_common():
    return load(13, "common")


def beta_eff() -> float:
    return float(data.reg("hrr.beta_eff"))        # (b) ANL LEU


def fission_rate() -> float:
    return hv(32, "core.fission_rate")


def cumulative_yield(nuc: str) -> float:
    return hv(27, f"yield.u235.thermal.{nuc.lower().replace('-', '')}.cumulative")
