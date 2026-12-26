r"""Chapter 54 shared inputs.

The register group fire (A-1060 ... A-1079) holds the chapter's own values, each with its tag.  Standard gravity is
data/nuclear.d/ch46.yml.  Other chapters are read by name: the gaps, fans and pressures of Chapter 51 (register group
vent51 and its cascade program), the retention sum of Chapter 47 (published key and model function) and the liquid
placeholder of Chapter 55."""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import ROOT  # noqa: E402
import model as m  # noqa: E402
from homayoun.chapters import load  # noqa: E402

NL = chr(10)
G_N = data.nuclear()["civil46"]["g_n"]["value"]      # tag a, exact by definition


def out(name: str) -> str:
    return f"companion/ch54/expected/{name}.txt"


def F(name: str):
    return data.reg("fire." + name)


def T(nuclide: str) -> float:
    """Half-life in seconds (tag a, ENSDF via the book's data file)."""
    return data.half_life(nuclide, "s")


def hand47() -> dict:
    p = os.path.join(COMP, "ch47", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def k47(key: str) -> float:
    return float(hand47()[key]["value"])


GROW, MAT, ROOM, OPEN = F("growth"), F("materials"), F("rooms"), F("opening")
WALL, ELEM, PLUME, DET = (F("barrier_wall"), F("barrier_elements"),
                          F("plume"), F("detector"))
VOTE, SPR, GAS, SMOKE = F("vote"), F("sprinkler"), F("gas"), F("smoke")
PRES, FILT, STRAT, EGR = (F("pressure"), F("filter"), F("strategy"),
                          F("egress"))
WATER, SCORE = F("water"), F("scoring")
ALPHA = GROW["alpha_fast"]
AMB_C = PLUME["T_amb_C"]
ACT_DT = DET["act_T_C"] - AMB_C
H_RPH, A_RPH = ROOM["rph_height_m"], ROOM["rph_area_m2"]
RHO_A = OPEN["rho_amb"]
K_IN = m.inflow_coeff(OPEN["Cd"], OPEN["T_amb_K"], OPEN["T_gas_K"], RHO_A, G_N)
ALPHA_WALL = WALL["k_W_mK"] / (WALL["rho_kg_m3"] * WALL["c_J_kgK"])
PUZ = F("puzzle")
SHARE, GAM, P0 = PRES["share_gas"], PRES["gamma"], PRES["p_Pa"]
H_VOL = GAM * P0 / (GAM - 1.0)                       # J per m3 of gas, the same at every temperature

# ---- Chapter 51 by name: gaps, fans and pressures of the laboratory in the base state
NET51, OP51 = data.reg("vent51.network"), data.reg("vent51.opening")
P51, FLOW51, _ = load(51, "model").solve_cascade(NET51, OP51["Cd"], OP51["rho_air_kg_m3"])
CD51 = OP51["Cd"]
Q_LH = m.leak_vdot(P51[1] - P51[2], CD51, NET51["A_lab_cell_m2"], RHO_A)
FAN = NET51["extract_lab_m3_s"] + Q_LH               # the laboratory's own fan plus what leaves through the cell


SOOT = FILT["soot_yield"] / (FILT["heat_of_comb_MJ_kg"] * 1000.0)      # kg of soot per kJ of fire heat


def room(**k):
    """The sample room for zone.run; keywords replace single entries."""
    r = dict(area=A_RPH, height=H_RPH, A_cor=NET51["A_corr_lab_m2"], y_cor=PUZ["y_door_m"], A_out=NET51["A_lab_out_m2"],
             p_cor=P51[0], fan=0.0, Cd=CD51, rho_a=RHO_A, T_a=OPEN["T_amb_K"], h_vol=H_VOL, share=SHARE,
             c_plume=SMOKE["c_plume"], conv=SMOKE["convective_fraction"], soot=SOOT)
    r.update(k)
    return r


SMALL = dict(alpha=ALPHA, Q_max=PUZ["Q_max_kW"])


def heat_act(alpha=ALPHA, rti=None, h=H_RPH, r=None):
    """Heat-element activation time and the heat release at that time."""
    return m.heat_detector_time(alpha, h, DET["r_m"] if r is None else r,
                                DET["RTI"] if rti is None else rti, ACT_DT,
                                PLUME)


T_ACT, Q_ACT = heat_act()


def mq(x, spec=".4g"):
    return format(x, spec)
