"""Chapter 27 shared inputs (every register and nuclear-data key in one place)."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model  # noqa: E402  (companion/ch27/model.py)

ND = data.nuclear()
FPJ = float(data.reg("hrr.fissions_per_joule"))       # fission per joule (b)
T_MO_H = data.half_life("Mo-99", "h")                  # 65.924 h
LAM_MO = model.lam("Mo-99")                            # 1/s
Y_MO = model.yield_cum("Mo-99")                        # cumulative, U-235
NEA_T_MO_H = float(data.reg("nea27.half_life_quoted_h"))
CI = model.CI_BQ
T_IRR_D = float(data.reg("ch27.irradiation_days"))
DELAY_H = float(data.reg("ch27.eob_to_eop_hours"))
DEMAND_WEEK = float(data.reg("nea27.demand_end_2022"))
STOPPED = "MURR"   # the maker of its product halted Mo-99 in 2023 (NEA 7743, 2025); both cases are printed


def molar(nuc: str) -> float:
    """Atomic mass (g/mol) from the AME2020 mass excess."""
    a = int(nuc.split("-")[1].rstrip("m"))
    return a + data.mass_excess(nuc) / data.constant("u_c2_MeV")


def trap_flux_handover() -> dict:
    """Chapter 10's trap-flux hand-over, read by name (flat dict)."""
    ch10 = load(10, "handover")
    return ch10.load()
