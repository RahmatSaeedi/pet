"""Chapter 42 shared inputs, read once from the register group `site`
(data/register.d/ch42.yml, A-820 ... A-835; tag c, two entries tag b). Nothing is typed here that the
register holds. Every input is a teaching assumption of a FICTIONAL site (U-410).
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
from homayoun.report import Report as _Report  # noqa: E402
import model as m  # noqa: E402


class Report(_Report):
    """Report whose line() wraps text longer than the 78-column printing limit."""

    def line(self, text=""):
        import textwrap
        parts = str(text).split(chr(10))
        for part in parts:
            if len(part) <= 78:
                super().line(part)
            else:
                ind = len(part) - len(part.lstrip())
                for w in textwrap.wrap(part, 76, subsequent_indent=" " * (ind + 2), initial_indent=" " * ind):
                    super().line(w)
        return self

ROOT = os.path.dirname(COMP)
NL = chr(10)
BS = chr(92)

CAT = data.reg("site.catalogue")
FAULT = data.reg("site.source_fault")
AREA = data.reg("site.source_area")
SOURCES = [FAULT, AREA]
GM = data.reg("site.gmpe")
LIFE = data.reg("site.life_and_levels")
FLOOD = data.reg("site.flood")
WIND = data.reg("site.wind")
AC = data.reg("site.aircraft")
EXP = data.reg("site.explosion")
SCR = data.reg("site.screening")
MET = data.reg("site.met")
MC = data.reg("site.mcda")
OSC = data.reg("site.oscillator")
HAND = data.reg("site.hand_hazard")
PIRIE = data.reg("site.port_pirie")
PERIOD_OF = {"pga": 0.0, "T0p1": 0.1, "T0p2": 0.2, "T0p5": 0.5, "T1p0": 1.0, "T2p0": 2.0}
G = 9.80665


def out(name: str) -> str:
    return f"companion/ch42/expected/{name}.txt"


def csv(name: str) -> str:
    return f"diagrams/data/ch42-{name}.csv"


def sci(x: float, d: int = 3) -> str:
    """Math-mode scientific notation (Latin digits), with dollars."""
    if x == 0:
        return "$0$"
    e = int(math.floor(math.log10(abs(x))))
    a = x / 10 ** e
    if -2 <= e <= 3:
        return "$" + format(x, f".{d}g") + "$"
    return "$" + format(a, f".{d}g") + BS + "times10^{" + str(e) + "}$"


def num(x: float, spec: str = ".4g") -> str:
    return "$" + format(x, spec) + "$"


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (read by the
    validation-table generator, never the rounded print-outs)."""
    path = os.path.join(HERE, "expected", "valid.json")
    cur = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            cur = json.load(fh)
    cur.update({k: v for k, v in values.items()})
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)


def pub_load() -> dict:
    with open(os.path.join(HERE, "expected", "valid.json"), encoding="utf-8") as fh:
        return json.load(fh)


# ---- derived inputs used by several lessons (computed from the register, never typed)
Z_GRID = np.logspace(math.log10(0.02), math.log10(3.0), 40)


def curve(period_key: str = "pga", nm: int = 24, nr: int = 24):
    c = GM[period_key]
    return np.array([m.hazard(SOURCES, z, c, nm, nr) for z in Z_GRID])


def catalogue():
    """The synthetic catalogue: magnitudes rounded to dm, with the truncated GR law."""
    rng = np.random.default_rng(CAT["seed"])
    n = int(rng.poisson(CAT["nu_true"] * CAT["years"]))
    mags = m.gr_sample(rng, n, CAT["b_true"], CAT["mc"] - CAT["dm"] / 2.0, CAT["mmax_true"])
    mags = np.round(mags / CAT["dm"]) * CAT["dm"]
    mags = mags[mags >= CAT["mc"] - 1e-9]
    return mags


def flood_record(n=None, seed=None):
    rng = np.random.default_rng(FLOOD["seed"] if seed is None else seed)
    n = FLOOD["n_years"] if n is None else n
    from scipy.stats import genextreme
    x = genextreme.rvs(c=-FLOOD["xi_true"], loc=FLOOD["loc_m"], scale=FLOOD["scale_m"], size=n, random_state=rng)
    # the river of the lessons is the PRINTED record (table tbl-ch42-record, centimetres), so that a
    # reader can redo every fit; simulated records keep all digits
    return np.round(x, 2) if seed is None and n == FLOOD["n_years"] else x


FIRST_YEAR = 1976          # year label of the first entry; the record is invented, 1976 to 2005


def flood_truth(T):
    return m.gev_return_level(FLOOD["loc_m"], FLOOD["scale_m"], FLOOD["xi_true"], T)
