"""Chapter 33 shared helpers: register access, paths, the cached buildup runs."""
from __future__ import annotations

import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT, Report  # noqa: E402
import model as m  # noqa: E402  (companion/ch33/model.py)

RETRIEVED = "2026-12-03"
DATA_DIR = os.path.join(ROOT, "diagrams", "data")


def reg(key: str):
    return data.reg("ch33." + key)


def case_name(medium: str, energy: float) -> str:
    return f"{medium}_{energy:g}MeV".replace(".", "p")


def csv_path(medium: str, energy: float) -> str:
    return os.path.join(DATA_DIR, f"ch33-buildup-{case_name(medium, energy)}.csv")


def load_case(medium: str, energy: float) -> dict:
    """Read a cached buildup run (written by buildup_runs.py)."""
    import numpy as np
    rows = list(csv.DictReader(open(csv_path(medium, energy), encoding="utf-8")))
    out = {k: np.array([float(r[k]) for r in rows]) for k in ("mfp", "B", "se")}
    out["source"] = [r["source"] for r in rows]
    out["E0"], out["medium"] = energy, medium
    return out


def b_at(case: dict, x):
    import numpy as np
    return np.exp(np.interp(x, case["mfp"], np.log(case["B"])))
