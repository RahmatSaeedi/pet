"""Chapter 13 shared inputs: every register key the programs use, in one place.

Kinetics: ANL six families of the LEU BOL core (Ch 12 overlay, TECDOC-643
G-1 Table 3) with the book's Lambda (hrr.generation_time). Feedback: the ANL
38-50 C slopes (hrr.alpha_*). Thermal model: the two-node teaching model of
A-240/A-241 built from benchmark geometry and NIST water properties.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402  (companion/ch13/model.py)

P_NOM = float(data.reg("hrr.power")) * 1e6           # W


def dollar() -> float:
    """The book's dollar (hrr.beta_eff)."""
    return float(data.reg("hrr.beta_eff"))


def kin():
    """ANL LEU six-group set as Chapter 12's Kin (the reference solver's
    data type; model.py's functions accept it unchanged)."""
    pk = model.reference_kinetics()
    return pk.make_set("ANL LEU BOL", data.reg("hrr_kin12.beta_i_leu"),
                       data.reg("hrr_kin12.lambda_leu"),
                       data.reg("hrr.generation_time") * 1e-6)


def feedback(scale_f: float = 1.0, scale_c: float = 1.0) -> "model.Feedback":
    af = float(data.reg("hrr.alpha_doppler"))
    ac = float(data.reg("hrr.alpha_water_temperature")) + \
        float(data.reg("hrr.alpha_water_density"))
    return model.Feedback(af * scale_f, ac * scale_c)


def water(T: float, prop: str) -> float:
    """NIST water property at 1.7 bar, linear interpolation (SI units:
    rho kg/m3, cp J/(kg K), mu Pa s, k W/(m K))."""
    w = data.reg("water13.nist_isobar")
    v = model.interp(T, w["T_C"], w[prop])
    return v * 1000.0 if prop == "cp" else v


def geometry() -> dict:
    """Plate and channel dimensions (m) from the register."""
    t_m, w_m, h_m = (float(x) / 1000 for x in data.reg("hrr.meat").split("x"))
    return dict(n=int(data.reg("hrr_safety13.plates_total")),
                t_meat=t_m, w_meat=w_m, h=h_m,
                t_clad=float(data.reg("hrr.clad_thickness")) / 1000,
                gap=float(data.reg("hrr.water_channel")) / 1000,
                width=float(data.reg("hrr_safety13.channel_inner_width_mm")) / 1000)


def thermal_parts(P: float = P_NOM) -> dict:
    """Every intermediate quantity of the two-node model (A-240, A-241)."""
    g = geometry()
    n = g["n"]
    v_meat = g["t_meat"] * g["w_meat"] * g["h"]                 # m3 per plate
    v_clad = 2 * g["t_clad"] * g["w_meat"] * g["h"]
    rho_meat = float(data.reg("hrr_safety13.meat_density_leu")) * 1000
    rho_al = float(data.reg("water13.al_density")) * 1000
    cp_meat = float(data.reg("hrr_safety13.meat_cp_leu")) * 1000
    cp_al = float(data.reg("hrr_safety13.clad_cp")) * 1000
    C_meat = n * v_meat * rho_meat * cp_meat
    C_clad = n * v_clad * rho_al * cp_al
    Tin = float(data.reg("hrr.inlet_temperature"))
    Q = float(data.reg("hrr.coolant_flow")) / 3600.0             # m3/s
    mdot = Q * water(Tin, "rho")
    Wcp = mdot * water(Tin, "cp")
    Tc = Tin + P / (2 * Wcp)
    hyd = model.channel_hydraulics(g["width"], g["gap"], Q, n, water(Tc, "rho"),
                                   water(Tc, "mu"), water(Tc, "k"), water(Tc, "cp"))
    area = n * 2 * g["w_meat"] * g["h"]
    v_cool = n * g["width"] * g["gap"] * g["h"]
    C_cool = v_cool * water(Tc, "rho") * water(Tc, "cp")
    q2 = P / area
    k_meat = float(data.reg("hrr.meat_conductivity")) * 100     # W/(m K)
    k_clad = float(data.reg("hrr_safety13.clad_k")) * 100
    dT_meat = q2 * g["t_meat"] / (4 * k_meat)                    # centre-surface, slab heated in volume, both faces cooled
    dT_clad = q2 * g["t_clad"] / k_clad
    hA_film = hyd["h"] * area
    R_cond = (2.0 / 3.0 * dT_meat + dT_clad) / P if P > 0 else 0.0   # mean meat
    hA = 1.0 / (1.0 / hA_film + R_cond)
    return dict(g=g, C_meat=C_meat, C_clad=C_clad, Cf=C_meat + C_clad,
                C_cool=C_cool, Wcp=Wcp, mdot=mdot, Q=Q, Tin=Tin, Tc=Tc,
                hyd=hyd, area=area, hA_film=hA_film, hA=hA, q2=q2,
                dT_meat=dT_meat, dT_clad=dT_clad, dT_film=q2 / hyd["h"],
                transit=g["h"] / hyd["v"], v_cool=v_cool)


def thermal(nodes: int = 2, fd: float | None = None, scale_h: float = 1.0,
            scale_C: float = 1.0) -> "model.Thermal":
    p = thermal_parts()
    if fd is None:
        fd = float(data.reg("hrr_safety13.moderator_direct_heating"))
    return model.Thermal(Cf=p["Cf"] * scale_C, Cc=p["C_cool"], hA=p["hA"] * scale_h,
                         Wcp=p["Wcp"], Tin=p["Tin"], fd=fd,
                         h_exp=float(data.reg("ch13.heat_transfer")["flow_exponent"]),
                         nodes=nodes)


def solver_opts() -> dict:
    s = data.reg("ch13.solver")
    return dict(rtol=float(s["rtol"]), atol=float(s["atol"]),
                method=s["method"], max_step=float(s["max_step_s"]))


def bench_scram() -> "model.Scram":
    """RIA benchmark shutdown definition (G-0 p. 13; Ch 12 overlay)."""
    return model.Scram(worth=data.reg("hrr_kin12.tr_scram_worth") * dollar(),
                       delay=data.reg("hrr_kin12.tr_trip_delay"),
                       duration=data.reg("hrr_kin12.tr_scram_time"),
                       p_trip=data.reg("hrr_kin12.tr_trip_power"))


def lof_scram() -> "model.Scram":
    return model.Scram(worth=data.reg("hrr_kin12.tr_scram_worth") * dollar(),
                       delay=data.reg("hrr_safety13.lof_trip_delay"),
                       duration=data.reg("hrr_kin12.tr_scram_time"),
                       flow_trip=data.reg("hrr_safety13.lof_trip_flow_fraction"))


def hot_channel(Tin: float, Tf, Tc):
    """Teaching hot-spot clad estimate (A-250) from node temperatures."""
    F_RL = float(data.reg("hrr.hcf_radial_local"))
    F_z = float(data.reg("hrr.hcf_axial"))
    F_E = float(data.reg("hrr.hcf_engineering"))
    Tout = 2 * np.asarray(Tc) - Tin
    return Tin + F_RL * F_E * (Tout - Tin) + F_RL * F_z * F_E * (np.asarray(Tf) - np.asarray(Tc))


def sf(x: float, n: int = 4) -> str:
    return f"{x:.{n}g}"
