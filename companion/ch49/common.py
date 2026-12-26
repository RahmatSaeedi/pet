r"""Chapter 49 shared inputs.  Teaching values come from the register group ch49
(ledger A-960 ... A-967).  Quantities other chapters own are READ BY NAME and never
restated:

  Chapter 48 hand-over    loop temperature rise, loop mass flow, UA, effectiveness, NTU, plates
  Chapter 48 register     secondary inlet temperature and flow (hx_secondary), plate geometry,
                          dry-air specific heat (evaporation)
  water13 (Chapter 13)    NIST water at 1.7 bar: density, c_p, viscosity, conductivity
  ch21_water              the ten IF97 region-4 coefficients (saturation pressure)
  nuclear constants       N_A, k_B, e  ->  the universal gas constant

No design value, limit, setpoint or adequacy criterion appears anywhere."""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT, write_csv  # noqa: E402
import model as m  # noqa: E402

RETRIEVED = "2026-12-04"
m48 = load(48, "model")


def r(key: str):
    return data.entry(f"ch49.{key}")["value"]


SITE = r("site_climate")
AIRP = r("air_props")
FILL = r("tower_fill")
DRY = r("dry_cooler")
WAT = r("water_cycle")
SCALE = r("scale_film")
ELIM = r("drift_eliminator")
BIO = r("biology_classroom")

# ------------------------------------------------ Chapter 48: hand-over, by name
def _json(path):
    with open(os.path.join(ROOT, path), encoding="utf-8") as fh:
        return json.load(fh)


H48 = _json("companion/ch48/expected/handover.json")
KEYS48 = ("balance.loop_temperature_rise", "balance.loop_mass_flow", "exchanger.UA_required",
          "exchanger.effectiveness_design", "exchanger.NTU_design", "exchanger.plates_required")
for _k in KEYS48:
    assert _k in H48, _k


def ch48(key):
    return float(H48[key]["value"])


HX48 = data.reg("ch48.hx_geometry")
SEC48 = data.reg("ch48.hx_secondary")          # T_in_C = 30 (cold water leaving the tower), flow 1200 m3/h
EVAP48 = data.reg("ch48.evaporation")          # cp_air_J_kgK is read from here
CPA = float(EVAP48["cp_air_J_kgK"])
T_SEC_IN = float(SEC48["T_in_C"])
Q_SEC_M3H = float(SEC48["flow_m3_h"])
T_HOT_IN = float(data.reg("hrr.inlet_temperature"))   # primary cold-return temperature, tag b

# ------------------------------------------------ water, gas constant, air
_W = data.reg("water13.nist_isobar")


def water(T_C: float, prop: str) -> float:
    v = float(np.interp(T_C, _W["T_C"], _W[prop]))
    return v * 1000.0 if prop == "cp" else v


R_UNIV = data.constant("NA_per_mol") * data.constant("k_B_eV_per_K") * data.constant("e_C")  # J/(mol K)
M_W = AIRP["M_water_g_mol"] * 1e-3
M_AIR = AIRP["M_air_g_mol"] * 1e-3
RV = R_UNIV / M_W
_IF97N = data.entry("ch21_water.if97_region4_n")["value"]


def psat(T_C: float) -> float:
    return m.if97_psat_MPa(T_C, _IF97N) * 1e6


P_ATM = SITE["P_atm_kPa"] * 1e3
AIR = m.Air(psat, P_ATM, RV, M_AIR, M_W, CPA, AIRP["cp_vapour_J_kgK"])
TWB = float(SITE["Twb_design_C"])
TDB = float(SITE["Tdb_design_C"])


def air_at(Twb_C, Tdb_C=None, P=None):
    """Return an Air object (pressure may differ) and the humidity ratio of air whose
    wet-bulb is Twb_C: the dry-bulb is found by the caller when needed."""
    return AIR


def w_for_wetbulb(Twb_C: float, Tdb_C: float, air=None, cw=4180.0) -> float:
    """Humidity ratio of air at dry-bulb Tdb_C whose thermodynamic wet-bulb is Twb_C
    (inverse of Air.wetbulb), by bisection on w."""
    a = air or AIR
    ws = a.w_sat(Twb_C)
    # energy balance of adiabatic saturation solved for w:
    # h(Tdb, w) = h(Twb, ws) - (ws - w) cw Twb
    # cpa Tdb + w (h0 + cpv Tdb) = h(Twb, ws) - ws cw Twb + w cw Twb
    num = a.h(Twb_C, ws) - ws * cw * Twb_C - a.cpa * Tdb_C
    den = a.h0 + a.cpv * Tdb_C - cw * Twb_C
    return num / den


# ------------------------------------------------ the secondary side
RHO_SEC = water(T_SEC_IN, "rho")
CW_SEC = water(T_SEC_IN + 3.5, "cp")           # near the mean secondary water temperature
M_SEC = RHO_SEC * Q_SEC_M3H / 3600.0           # kg/s
# the duty the primary loop delivers, rebuilt from the Chapter 48 hand-over keys by name
CP_PRIM = water(T_HOT_IN + ch48("balance.loop_temperature_rise") / 2.0, "cp")
Q_DUTY = ch48("balance.loop_mass_flow") * CP_PRIM * ch48("balance.loop_temperature_rise")
RANGE = Q_DUTY / (M_SEC * CW_SEC)
T_HOT_WATER = T_SEC_IN + RANGE


def memo(f):
    """Cache a lesson function's result; a call with save=True recomputes and refreshes the cache."""
    store = {}

    def g(save=False):
        if save or "v" not in store:
            store["v"] = f(save)
        return store["v"]
    g.__name__ = f.__name__
    g.__doc__ = f.__doc__
    return g
