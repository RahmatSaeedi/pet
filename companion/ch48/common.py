"""Chapter 48 shared inputs.  Teaching values come from the register group
ch48 (ledger A-940 ... A-954).  Quantities other chapters own are READ BY NAME
and never restated:

  Chapter 19/20/21 hand-overs   the benchmark loop flow, core speeds, core dp
  Chapter 22 register + model   the teaching pool, the pump, Way-Wigner decay
                                heat, the flywheel time constant
  Chapter 32 hand-over          N-16 rate, concentration, photon yield, kerma
  Chapter 33/34 data            NIST photon tables (water, air)
  Chapter 46 hand-over          one structural key (crack leakage)

No operating limit, setpoint or adequacy criterion appears anywhere."""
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


def r(key: str):
    return data.entry(f"ch48.{key}")["value"]


HX = r("hx_geometry")
SEC = r("hx_secondary")
HXDP = r("hx_dp")
PUMP = r("pump")
PIPE = r("piping")
HAM = r("hammer")
ORI = r("orifice")
INV = r("inventory")
EVAP = r("evaporation")
STRAT = r("stratification")
N16T = r("n16")
FLY = r("flywheel")
COST = r("pipe_cost")
PONY = r("decay_history")
# pipe steel modulus: read by name from Chapter 24 (304L, tag b), not restated here
_SS304L = data.entry("materials24.ss304l")      # register accessor: value, tag and source together
E_PIPE_GPA = float(_SS304L["value"]["E_GPa"])
E_PIPE_TAG = str(_SS304L["tag"])
E_PIPE_SRC = str(_SS304L["source"])

# ------------------------------------------------ benchmark and Chapter 22
P_NOM = float(data.reg("hrr.power")) * 1e6           # W (b, TECDOC-233)
Q_TOT = float(data.reg("hrr.coolant_flow")) / 3600.0  # m3/s (b, TECDOC-643 G-0)
T_IN = float(data.reg("hrr.inlet_temperature"))       # degC (b)
P_IN_BAR = float(data.reg("hrr.inlet_pressure"))      # bar abs (b)
POOL = data.reg("ch22.pool")        # teaching pool, A-421
PUMP22 = data.reg("ch22.pump")      # teaching pump, A-422
V_POOL = float(POOL["volume_m3"])
A_SURF = float(POOL["surface_m2"])
DEPTH = float(POOL["depth_m"])
CORE_TOP = float(POOL["core_top_depth_m"])
T_POOL0 = float(POOL["T0_C"])

_W = data.reg("water13.nist_isobar")


def water(T_C: float, prop: str) -> float:
    """NIST water at 1.7 bar (Chapter 13 overlay), SI: rho kg/m3, cp J/(kg K),
    mu Pa s, k W/(m K), by linear interpolation in the 20..100 degC rows."""
    v = float(np.interp(T_C, _W["T_C"], _W[prop]))
    return v * 1000.0 if prop == "cp" else v


def prandtl(T_C: float) -> float:
    return water(T_C, "cp") * water(T_C, "mu") / water(T_C, "k")


def beta_water(T_C: float) -> float:
    """Volumetric expansion coefficient from the tabulated densities."""
    Ts, rh = np.array(_W["T_C"], float), np.array(_W["rho"], float)
    d = np.gradient(rh, Ts)
    return float(-np.interp(T_C, Ts, d) / np.interp(T_C, Ts, rh))


def _json(path):
    with open(os.path.join(ROOT, path), encoding="utf-8") as fh:
        return json.load(fh)


H20 = _json("companion/ch20/expected/handover.json")
H32 = _json("companion/ch32/expected/handover.json")
H46 = _json("companion/ch46/expected/handover.json")
H36 = _json("companion/ch36/expected/handover.json")

READS = {
    "ch20": ("dp_core_Pa", "v_channel_m_s", "T_props_C", "bypass_fraction"),
    "ch32": ("n16.rate_per_O16_atom", "n16.concentration_core_exit",
             "n16.photons_per_decay", "n16.hold_time_per_decade", "gammaK.N-16"),
    "ch36": ("grace.time_to_boiling_adiabatic.equilibrium_core", "grace.time_to_boiling_adiabatic.equilibrium_core_and_rack"),
    "ch46": ("leakage.reference_wall.litres_per_day_per_metre_of_crack",),
}
for _k in READS["ch20"]:
    assert _k in H20, _k
for _k in READS["ch32"]:
    assert _k in H32, _k
for _k in READS["ch36"]:
    assert _k in H36, _k
for _k in READS["ch46"]:
    assert _k in H46, _k


def ch20(key):
    return H20[key] if not isinstance(H20[key], dict) else H20[key]["value"]


def ch32(key):
    return float(H32[key]["value"])


def ch36(key):
    return float(H36[key]["value"])


def ch46(key):
    return float(H46[key]["value"])


def ch46_leak_band(key="leakage.reference_wall.litres_per_day_per_metre_of_crack",
                   zeta_lo=0.01, zeta_hi=1.00):
    """(value, zeta, low, high): the producer's value, the reduction factor
    PARSED OUT of the producer's own note at run time, and the value rescaled
    linearly in zeta to the band [zeta_lo, zeta_hi].  The cubic-law leak is
    linear in the reduction factor.  The band ends are the range the Chapter
    46 reviewers verified (an order of magnitude or more, tag c)."""
    import re
    e = H46[key]
    z = float(re.search(r"reduction factor ([0-9.]+)", e["note"]).group(1))
    v = float(e["value"])
    return v, z, v * zeta_lo / z, v * zeta_hi / z


m22 = load(22, "model")


def rack_power() -> float:
    """Full rack of spent elements (W): Chapter 22's own printed total."""
    with open(os.path.join(ROOT, "companion", "ch22", "expected", "l_storage_b.txt"), encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("total rack decay power"):
                return float(ln.split()[-2]) * 1e3
    raise RuntimeError("Chapter 22 rack power line not found")


def total_ratio(t_s) -> float:
    """Decay heat plus delayed-neutron fission after a scram at t = 0, relative to
    nominal power: the CSV that Chapter 22's lesson prints as tbl-ch22-ratio."""
    sc = load(22, "common").load_csv("scram")
    return float(np.interp(t_s, sc[:, 0], sc[:, 1] + sc[:, 2]))


def lam_n16():
    return float(np.log(2.0) / data.nuclear()["photon32"]["nuclides"]["N-16"]["half_life_s"])


def photon_table(mat: str):
    """(E, mu_rho, mu_en_rho) arrays from the NIST rows held in Chapter 33's data."""
    t = data.nuclear()["shielding_xs"]["compounds_nist"][mat]["rows"]
    a = np.array(t, float)
    return a[:, 0], a[:, 1], a[:, 2]


def loglog(E, xs, ys, e):
    return float(np.exp(np.interp(np.log(e), np.log(xs), np.log(ys))))


def t1_22() -> float:
    """Chapter 22's one-cycle operating time (s), read from its helper module."""
    return float(load(22, "we_common").T1)


def decay_ratio(t_s, ncyc: int = 1) -> float:
    """Decay power / nominal by the SUMMATION basis of Chapter 22 (D-914a: its
    ENDF/B-VIII.0 groups plus U-239/Np-239), after `ncyc` cycles of Chapter 14's
    history (1 = one full-power cycle, more = Chapter 22's cycle_segments)."""
    w = load(22, "we_common")
    seg = None if ncyc == 1 else load(22, "common").cycle_segments(int(ncyc))
    return float(w.ratio([t_s], seg)[0])


def decay_energy(t_s, ncyc: int = 1) -> float:
    """Decay energy (J) from shutdown to t_s, same basis."""
    w = load(22, "we_common")
    seg = None if ncyc == 1 else load(22, "common").cycle_segments(int(ncyc))
    return float(w.energy(t_s, seg))


def ww_ratio(t_s) -> float:
    """Way-Wigner ratio of Chapter 22 after one cycle (the comparison basis)."""
    return float(m22.way_wigner_ratio(t_s, t1_22()))


H19_RISE = float(_json("companion/ch19/expected/handover.json")["mean_channel_rise_K"])

_SAT = data.reg("water22.nist_saturation")
_VP_A, _VP_B = m.vapour_pressure_fit(_SAT["T_C"], _SAT["p_bar"])

def hfg_100() -> float:
    """Latent heat of vaporisation (J/kg) at 100 C, read from the book's own NIST rows
    (water22.nist_saturation: h_v - h_l, kJ/kg, linear interpolation).  Used for the
    BOIL-OFF of the lessons g; the 2.4 MJ/kg of A-948 stays the evaporation value
    at 30..65 C, where the table does not reach."""
    T = np.array(_SAT["T_C"], float)
    d = np.array(_SAT["h_v"], float) - np.array(_SAT["h_l"], float)
    return float(np.interp(100.0, T, d)) * 1e3



_IF97N = data.entry("ch21_water.if97_region4_n")["value"]


def psat_cc(T_C: float) -> float:
    """Clausius-Clapeyron fit to the book's 97..128 degC table (Pa).  Used
    ONLY to show what an extrapolation does; it is not an input anywhere."""
    return m.vapour_pressure(T_C, _VP_A, _VP_B) * 1e5


def psat(T_C: float) -> float:
    """Saturation pressure (Pa) from the IAPWS-IF97 region-4 equation with the
    ten coefficients the book holds (ch21_water, tag b); it reproduces the
    26 rows of the book's own water22 table to 2.1e-4 (see l_e_npsh)."""
    return m.if97_psat_MPa(T_C, _IF97N) * 1e6


def evap_flux(T_surf_C: float, T_air_C=None, RH=None) -> float:
    """Evaporation mass flux (kg/m2/s) of the pool surface."""
    Ta = EVAP["T_air_C"] if T_air_C is None else T_air_C
    rh = EVAP["RH"] if RH is None else RH
    return m.evaporation_flux(EVAP["h_air_W_m2K"], EVAP["rho_air_kg_m3"], EVAP["cp_air_J_kgK"],
                              EVAP["Le"], T_surf_C, psat(T_surf_C), Ta, psat(Ta), rh)


def hfg_evap(T_C: float) -> float:
    """Latent heat (J/kg) at T_C from the exact Clapeyron relation
    h_fg = T (v_v - v_l) dp_sat/dT, built ONLY from data the chapter already
    holds: the IF97 region-4 psat (tag b), the ideal-gas saturated vapour
    density of lesson g5 and the liquid density of the book's water rows.
    The vapour is treated as an ideal gas, which is a small (about 0.5 %)
    overestimate of its density at these pressures."""
    T = T_C + 273.15
    dpdT = (psat(T_C + 0.05) - psat(T_C - 0.05)) / 0.1
    v_v = 1.0 / m.rho_vapour(psat(T_C), T_C)
    v_l = 1.0 / water(T_C, "rho")
    return T * (v_v - v_l) * dpdT


def evap_power(T_surf_C: float, area=None):
    """(kg/s, W) evaporated from the pool surface; the latent heat is the
    derived hfg_evap(T), not the recalled EVAP['hfg_MJ_kg'] (kept only as the
    comparison value of A-948)."""
    A = A_SURF if area is None else area
    q = evap_flux(T_surf_C) * A
    return q, q * hfg_evap(T_surf_C)


def out(name):
    return os.path.join(ROOT, "companion", "ch48", "expected", name + ".txt")
