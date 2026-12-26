"""Chapter 20 shared inputs: every register key the programs use, in one place.

Geometry: benchmark element and plate data (hrr, hyd20, hrr_safety13); the
teaching interpretation of channels, fittings and bypass paths (ch20, tag c).
Water: NIST isobar at 1.7 bar (water13). Every program imports from here.
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
import model  # noqa: E402  (companion/ch20/model.py)

MM = 1.0e-3


def reg(key):
    return data.reg(key)


# ------------------------------------------------------------------ water
_W = data.reg("water13.nist_isobar")


def water(T: float) -> dict:
    """Density, viscosity, cp and k of water at 1.7 bar, linear interpolation."""
    return {"T": T,
            "rho": model.interp(T, _W["T_C"], _W["rho"]),
            "mu": model.interp(T, _W["T_C"], _W["mu"]),
            "cp": model.interp(T, _W["T_C"], _W["cp"]) * 1e3,
            "k": model.interp(T, _W["T_C"], _W["k"])}


T_IN = float(data.reg("hrr.inlet_temperature"))          # 38 C
P_IN_BAR = float(data.reg("hrr.inlet_pressure"))         # 1.7 bar abs
POWER = float(data.reg("hrr.power")) * 1e6               # W
Q_NOM_M3H = float(data.reg("hrr.coolant_flow"))          # 1000 m3/h
W_NOM = Q_NOM_M3H / 3600.0 * water(T_IN)["rho"]          # kg/s (volume flow at inlet)

# ------------------------------------------------------------------ geometry (b)
N_STD = int(data.reg("hrr.n_standard"))                  # 21
N_CTL = int(data.reg("hrr.n_control"))                   # 4
N_PL_STD = int(data.reg("hrr.plates_standard"))          # 23
N_PL_CTL = int(data.reg("hrr.plates_control"))           # 17 fuel plates
T_PLATE = float(data.reg("hrr.plate_thickness")) * MM    # 1.27 mm
T_CLAD = float(data.reg("hrr.clad_thickness")) * MM      # 0.38 mm
T_MEAT = T_PLATE - 2 * T_CLAD                            # 0.51 mm
GAP = float(data.reg("hrr.water_channel")) * MM          # 2.23 mm
WIDTH = float(data.reg("hrr_safety13.channel_inner_width_mm")) * MM   # 66.5 mm
PITCH_X, PITCH_Y = (float(s) * MM for s in str(data.reg("hrr.pitch")).split("x"))
HEIGHT = float(data.reg("hrr.active_height")) * MM       # 600 mm


def ch20(key):
    return data.reg("ch20." + key)

# ------------------------------------------------------------------ teaching model
L_CH = float(data.reg("hyd20.plate_length_cm")) * 1e-2   # 0.625 m channel length
_D = data.reg("hyd20.element_depth_mm")
BOX_AREA = WIDTH * float(_D["with_support_plate"]) * MM  # 66.5 x 80.5 mm
STACK_STD = N_PL_STD * T_PLATE + (N_PL_STD - 1) * GAP    # 78.27 mm
OUTER_GAP = PITCH_Y - STACK_STD                          # 2.73 mm (shared)
SLOT_GAP = 2 * GAP + T_PLATE                             # 5.73 mm absorber slot
BLADE = float(data.reg("hyd20.absorber_blade_cm")) * 1e-2


def props(T=None) -> dict:
    """Water at the property temperature of A-384 (inlet + half the rise)."""
    if T is None:
        w_in = water(T_IN)
        T = T_IN + 0.5 * POWER / (W_NOM * w_in["cp"])
    return water(T)


def fittings(q_elem_nom: float, w: dict) -> tuple:
    """End-fitting loss of one element referred to the nozzle velocity
    (A-382): box entry, box->nozzle contraction, nozzle friction (f at the
    nominal element flow), nozzle exit. Returns (k_ref, a_noz, parts)."""
    fit = ch20("fittings")
    d = fit["nozzle_d_mm"] * MM
    a_noz = 3.141592653589793 * d * d / 4
    v_n = q_elem_nom / a_noz
    re_n = model.reynolds(w["rho"], v_n, d, w["mu"])
    f_n = model.f_blasius(re_n)
    parts = {
        "box_entry": fit["box_entry_K"] * (a_noz / BOX_AREA) ** 2,
        "nozzle_contraction": model.k_contraction(a_noz / BOX_AREA),
        "nozzle_friction": f_n * fit["nozzle_L_mm"] * MM / d,
        "nozzle_exit": fit["nozzle_exit_K"],
    }
    return sum(parts.values()), a_noz, parts


def std_channels(gap_inner=GAP, n_inner=None, model_f="blasius"):
    """Channels of one standard element (A-380): inner channels plus one
    shared outer channel (two halves). Inlet contraction and outlet
    expansion use sigma = channel area / box area."""
    n_inner = (N_PL_STD - 1) if n_inner is None else n_inner
    a_ch = n_inner * WIDTH * gap_inner + WIDTH * OUTER_GAP
    sig = a_ch / BOX_AREA
    kin, kout = model.k_contraction(sig), model.k_expansion(sig)
    return [model.Channel("inner", WIDTH, gap_inner, L_CH, n=n_inner,
                          k_in=kin, k_out=kout, model=model_f),
            model.Channel("outer", WIDTH, OUTER_GAP, L_CH, n=1,
                          k_in=kin, k_out=kout, model=model_f)], sig


def ctl_channels(rods="withdrawn", model_f="blasius"):
    """Channels of one control element (A-380, A-381): 18 fuel-cooling
    channels, two absorber slots (open, or split by a blade), outer channel."""
    slots = ([("slot", SLOT_GAP, 2)] if rods == "withdrawn"
             else [("slot-half", 0.5 * (SLOT_GAP - BLADE), 4)])
    a_ch = (18 * GAP + OUTER_GAP + sum(g * n for _, g, n in slots)) * WIDTH
    sig = a_ch / BOX_AREA
    kin, kout = model.k_contraction(sig), model.k_expansion(sig)
    ch = [model.Channel("fuel", WIDTH, GAP, L_CH, n=18, k_in=kin, k_out=kout,
                        model=model_f),
          model.Channel("outer", WIDTH, OUTER_GAP, L_CH, n=1, k_in=kin,
                        k_out=kout, model=model_f)]
    ch += [model.Channel(nm, WIDTH, g, L_CH, n=n, k_in=kin, k_out=kout,
                         model=model_f) for nm, g, n in slots]
    return ch, sig


def bypass_paths():
    """Teaching bypass paths (A-383)."""
    b = ch20("bypass")
    mu = b["orifice_mu"]
    k_or = 1.0 / mu ** 2
    a_trap = 3.141592653589793 * (b["trap_orifice_d_mm"] * MM) ** 2 / 4
    a_hole = 3.141592653589793 * (b["other_holes_d_mm"] * MM) ** 2 / 4
    leak = model.Channel("leak", 3.141592653589793 * b["leak_od_mm"] * MM,
                         b["leak_clearance_mm"] * MM, b["leak_L_mm"] * MM,
                         n=N_STD + N_CTL, k_extra=b["leak_K"])
    return [model.Orifice("trap", a_trap, k_or, 1),
            model.Orifice("holes", a_hole, k_or, b["other_holes_n"]),
            model.Path("leak", [leak], n=1)]


def core(rods="withdrawn", gap_inner=GAP, model_f="blasius", with_bypass=True,
         k_in=None):
    """The core network at the nominal flow. Returns a dict of results."""
    w = props()
    q_tot = W_NOM / w["rho"]
    q_elem0 = q_tot / (N_STD + N_CTL)
    k_fit, a_noz, parts = fittings(q_elem0, w)
    s_ch, s_sig = std_channels(gap_inner, model_f=model_f)
    c_ch, c_sig = ctl_channels(rods, model_f=model_f)
    std = model.Path("std", s_ch, a_fit=a_noz, k_fit=k_fit, n=N_STD)
    ctl = model.Path("ctl", c_ch, a_fit=a_noz, k_fit=k_fit, n=N_CTL)
    if k_in is not None:                  # override the plate-inlet loss
        for ch in s_ch + c_ch:
            ch.k_in = k_in
    paths = [std, ctl] + (bypass_paths() if with_bypass else [])
    dp, flows, it = model.solve_network(paths, q_tot, w["rho"], w["mu"])
    q_s, dpc_s = std.split(dp, w["rho"], w["mu"])
    q_c, dpc_c = ctl.split(dp, w["rho"], w["mu"])
    return {"w": w, "q_tot": q_tot, "dp": dp, "flows": flows, "paths": paths,
            "std": std, "ctl": ctl, "q_std": q_s, "q_ctl": q_c,
            "dpc_std": dpc_s, "dpc_ctl": dpc_c, "k_fit": k_fit, "a_noz": a_noz,
            "fit_parts": parts, "sig_std": s_sig, "sig_ctl": c_sig, "it": it}


def pressure_profile(v: float, w: dict, sig: float, v_box: float,
                     p_in_pa: float, z, k_in=None):
    """Static pressure along a channel for downward flow (lesson j-pressure).
    p_in_pa: pressure in the upper end box (A-389: the benchmark's 1.7 bar);
    z measured downward from the plate inlet. Contraction loss and the
    acceleration (Bernoulli) at the inlet, then friction and gravity."""
    rho, mu = w["rho"], w["mu"]
    k_in = model.k_contraction(sig) if k_in is None else k_in
    dh = model.slot_dh(WIDTH, GAP)
    f = model.f_channel(model.reynolds(rho, v, dh, mu), GAP / WIDTH)
    p0 = p_in_pa + 0.5 * rho * (v_box ** 2 - v ** 2) - k_in * model.dyn(rho, v)
    return [p0 - f * zz / dh * model.dyn(rho, v) + rho * model.G * zz for zz in z]
