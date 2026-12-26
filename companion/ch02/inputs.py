"""Chapter 2 inputs, read from the data files (one place for every key)."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402

PET_NUCLIDES = ["F-18", "C-11", "N-13", "O-15", "Ga-68", "Rb-82", "Cu-64",
                "Zr-89", "I-124"]
T_HALF_F18 = data.half_life("F-18", "min")
C_LIGHT = data.constant("c_m_per_s")


def scanner_hs1() -> model.Scanner:
    """The teaching scanner HS-1 (register group hs1, A-020)."""
    g = "hs1."
    return model.Scanner(
        trues=1e3 * data.reg(g + "trues_kcps_per_kBqmL"),
        sf=data.reg(g + "scatter_fraction"),
        singles=1e6 * data.reg(g + "singles_Mcps_per_kBqmL"),
        pair_frac=data.reg(g + "coinc_pair_fraction"),
        window_s=1e-9 * data.reg(g + "ctw_ns"),
        dead_s=1e-9 * data.reg(g + "deadtime_ns"))


def published(name: str) -> dict:
    """A published scanner row as a dict (None where not verified)."""
    keys = ["afov_cm", "tof_ps", "s_cps_per_kBq", "necr_kcps", "necr_at"]
    return dict(zip(keys, data.reg("pet_scanners." + name)))


def beta_plus(nuc: str) -> float:
    """Beta+ intensity per decay as a fraction."""
    return float(data.nuc(nuc)["beta_plus"]["intensity"]) / 100.0


def range_fwhm(nuc: str) -> float:
    return float(data.nuc(nuc)["range_fwhm_mm"]["value"])
