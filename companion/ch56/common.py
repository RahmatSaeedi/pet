r"""Chapter 56 shared inputs.

Routes for reading other chapters, each named where it is used:
  Route A  the register row of ANOTHER chapter read by name (data.reg), with its own tag:
           Chapter 29 target29.gas_chamber and target29.nitrogen_density_1atm,
           Chapter 26 ch26.pneumatic, Chapter 44 hf.crane and hf.maintenance,
           Chapter 22 ch22.pool (depth and core-top depth only; the volume is not read, U-555).
  Route B  Chapter 21's IF97 region-4 coefficients (tag b) through Chapter 48's function.
  Route C  Chapter 20's Blasius friction factor, called by name.
Chapter 56's own teaching values are the register group aux56 (A-1100 ... A-1117, tag c).
Raw strings only."""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model as m  # noqa: E402

NL = chr(10)


def out(name: str) -> str:
    return f"companion/ch56/expected/{name}.txt"


def A(name: str):
    return data.reg("aux56." + name)


M20 = load(20, "model")
M48 = load(48, "model")
M38 = load(38, "model")

NUC = data.nuclear()
C = NUC["constants"]
R = m.gas_constant(C["NA_per_mol"]["value"], C["k_B_eV_per_K"]["value"], C["e_C"]["value"])
AW = {k: v["value"] for k, v in NUC["atomic_weight"].items()}
M_N2 = 2.0 * AW["N"]                   # g/mol
M_O2 = 2.0 * AW["O"]
M_HE = AW["He"]
M_AR = AW["Ar"]
M_H2O = 2.0 * AW["H"] + AW["O"]
M_H2 = 2.0 * AW["H"]

REF = A("ref_conditions")
P0 = REF["p_ref_Pa"]
T0 = REF["T_ref_K"]
G = REF["g_m_s2"]
MU = REF["mu_air_Pa_s"]
COMP_AIR = A("air_composition")
M_AIR = m.molar_mass_mix(COMP_AIR, {"N2": M_N2, "O2": M_O2, "Ar": M_AR})
RHO_AIR0 = m.density_ideal(P0, T0, M_AIR * 1e-3, R)
CONS = A("consumers")
SUP = A("supply")
MOI = A("moisture")
FIL = A("filters")
PNE = A("pneumatic")
CYL = A("cylinder")
ORI = A("orifice")
PUR = A("purge")
ROOM = A("room")
LAB = A("lab")
FLM = A("flammable")
LOAD = dict(A("crane_loads"))
ROPE = A("rope")
WDROP = A("water_drop")
SCR = A("screening")
REL = A("reliability")

WKD, GTS, NIST = A("weekend"), A("gauge_test"), A("gas_nist")


def hv(ch: int, key: str) -> float:
    """A published hand-over value of another chapter, by name."""
    with open(os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json"), encoding="utf-8") as fh:
        return float(json.load(fh)[key]["value"])


# the plug of Chapter 44, by name, second in the list of loads
_plug = hv(44, "route.plug_mass_t") * 1000.0
LOAD["names"] = [LOAD["names"][0], "plug"] + LOAD["names"][1:]
LOAD["mass_kg"] = [LOAD["mass_kg"][0], _plug] + LOAD["mass_kg"][1:]

CH26 = data.reg("ch26.pneumatic")
CH29 = data.reg("target29.gas_chamber")
CH29_RHO = data.entry("target29.nitrogen_density_1atm")
CH44C = data.reg("hf.crane")
CH44M = data.reg("hf.maintenance")
CH22 = data.reg("ch22.pool")
IF97_N = data.reg("ch21_water.if97_region4_n")
D_TUBE = CH26["tube_diameter_cm"] / 100.0      # m, Chapter 26 (A-503)


def psat(T_C: float) -> float:
    """Saturation pressure of water in Pa (IF97 above 0.01 C, ice extension below)."""
    return m.psat_water_Pa(T_C, IF97_N, M48.if97_psat_MPa, MOI["L_sub_J_kg"], M_H2O * 1e-3, R)


def fa(x, spec=""):
    return format(x, spec).translate(str.maketrans("0123456789.-", "۰۱۲۳۴۵۶۷۸۹٫-"))


import math  # noqa: E402

A_TUBE = math.pi / 4.0 * D_TUBE ** 2
DP_PA = PNE["dp_bar"] * 1.0e5
P_MEAN = P0 + 0.5 * DP_PA
# one round trip moves a tube volume of air at mean pressure out and again back (free-air litres)
SHOT_FREE_L = 2.0 * A_TUBE * PNE["L_m"] * 1000.0 * P_MEAN / P0


def publish(**values) -> None:
    """Merge UNROUNDED values into expected/valid.json (read by the tables, checks and exercises)."""
    path = os.path.join(HERE, "expected", "valid.json")
    cur = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            cur = json.load(fh)
    cur.update({k: float(v) for k, v in values.items()})
    with open(path, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)
        fh.write(NL)


def V() -> dict:
    with open(os.path.join(HERE, "expected", "valid.json"), encoding="utf-8") as fh:
        return json.load(fh)
