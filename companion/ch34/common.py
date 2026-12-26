"""Chapter 34 shared inputs: nuclear data from data/nuclear*.yml, NIST shield
tables from data/nuclear.d/ch34.yml, teaching values from the register group
ch34. No design goal is typed in any program: a goal P is read from the
fictional jurisdiction register of A-660, or passed in as an argument."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from homayoun import data  # noqa: E402
from homayoun.report import Report, ROOT, write_csv  # noqa: E402
import model as m  # noqa: E402

RETRIEVED = "2026-12-24"
CSV_CURVE = os.path.join(ROOT, "diagrams", "data", "ch34-transmission.csv")


def r(key: str):
    return data.entry(f"ch34.{key}")["value"]


GOALS = r("goals_fictional")
P_A = GOALS["p_zone_a_mSv_per_a"]
P_B = GOALS["p_zone_b_mSv_per_a"]
ARCHER = r("archer_recalled")
OCC = r("occupancy")
UP = r("uptake_room")
GEO = r("geometry")
BODY = r("body")
FB = BODY["self_shield"]
A_FDG = data.reg("dose_coeff.planning_MBq")["fdg"]        # A-023 (= 250, A-008)


def key(chapter: int, name: str) -> float:
    """A published hand-over value of another chapter, read by name."""
    import json
    p = os.path.join(os.path.dirname(HERE), f"ch{chapter:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return float(json.load(fh)[name]["value"])


def _gamma_ch32() -> float:
    """Air-kerma-rate constant of F-18, read by name from Chapter 32 (owner,
    D-942). This chapter re-derives it only as a lesson (l_source), never uses
    its own copy and no longer publishes one."""
    return key(32, "gammaK.F-18")


GAMMA = _gamma_ch32()


def archer(mat: str):
    a, b, g = ARCHER[mat]
    return a, b, g


def archer_x(bt: float, mat: str) -> float:
    return m.archer_x(bt, *archer(mat))


def archer_b(x: float, mat: str) -> float:
    return m.archer_b(x, *archer(mat))


def curve(mat: str):
    """(x_cm, B, se) arrays of the slab Monte Carlo curve written by l_barrier."""
    rows = np.genfromtxt(CSV_CURVE, delimiter=",", names=True)
    sel = rows["mat"] == (1.0 if mat == "Pb" else 2.0)
    return rows["x_cm"][sel], rows["B"][sel], rows["se"][sel]


def mc_x(bt: float, mat: str) -> float:
    """Thickness (cm) for transmission bt from the tabulated MC curve (log-linear)."""
    x, b, _ = curve(mat)
    ok = b > 0
    lb = np.log(b[ok])
    xs = x[ok]
    if bt >= b[0]:
        return 0.0
    if bt < b[ok].min():
        raise ValueError(f"B={bt} below the tabulated MC curve of {mat}")
    return float(np.interp(np.log(bt), lb[::-1], xs[::-1]))


def b_of(x_cm: float, mat: str = "Pb") -> float:
    """Transmission of x_cm from the tabulated MC curve (log-linear)."""
    x, b, _ = curve(mat)
    return float(np.exp(np.interp(x_cm, x, np.log(b))))


def gate(mat: str):
    """Archer parameters fitted by Oumano et al. 2025 to their own GATE runs."""
    return data.nuclear()["archer_published"]["gate"][mat]
