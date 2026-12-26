"""Chapter 21 shared inputs: register values in one place, water properties,
the reference hot-channel state and readers of the hand-over outputs of the
chapters that own the inputs (D-908):

  * Chapter 15 owns the peaking factors (read by name from its outputs);
  * Chapter 19 owns the heat source and the axial power shape;
  * Chapter 20 owns the channel flow, velocity and pressure drop.

While the Chapter 19 / 20 hand-overs do not exist, this module computes
PROVISIONAL values from the benchmark data with this chapter's own tested
code and marks them "provisional (to be replaced by Ch 19/20 by name)";
`sources()` reports which source each value came from.
"""
from __future__ import annotations

import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import Report, write_csv, ROOT  # noqa: E402,F401
import model  # noqa: E402  (companion/ch21/model.py)

R = data.reg


# ------------------------------------------------------------ water

def _iso():
    """NIST isobar at 0.17 MPa: Chapter 13's 20-100 C table extended to the
    saturation temperature by this chapter's overlay (ch21.water_isobar_hot)."""
    t = R("water13.nist_isobar")
    try:
        ext = R("ch21_water.water_isobar_hot")
    except KeyError:
        ext = {name: [] for name in ("T_C", "rho", "cp", "mu", "k")}
    out = {}
    for name in ("T_C", "rho", "cp", "mu", "k"):
        out[name] = list(t[name]) + [v for v in ext[name]]
    return out


ISO = None


def props(T: float, name: str) -> float:
    """Liquid water property at 1.7 bar by linear interpolation:
    rho kg/m3, cp J/(kg K), mu Pa s, k W/(m K)."""
    global ISO
    if ISO is None:
        ISO = _iso()
    v = float(np.interp(T, ISO["T_C"], ISO[name]))
    return v * 1e3 if name == "cp" else v


def sat() -> dict:
    """Saturation properties at 1.7 bar (NIST; ch21.sat_017)."""
    s = R("ch21_water.sat_017")
    return {"T": s["T_C"], "rho_l": s["rho_l"], "rho_v": s["rho_v"],
            "h_fg": s["h_fg_kJkg"] * 1e3, "sigma": s["sigma_Nm"],
            "k_l": s["k_l"], "mu_l": s["mu_l"], "cp_l": s["cp_l_kJkgK"] * 1e3}


def sat_1bar() -> dict:
    """Saturation properties near 1 bar (NIST row at 0.10043 MPa), for the
    household-kettle comparison only."""
    s = R("ch21_water.sat_1bar")
    return {"T": s["T_C"], "p_bar": s["p_MPa"] * 10, "rho_l": s["rho_l"], "rho_v": s["rho_v"],
            "h_fg": s["h_fg_kJkg"] * 1e3, "sigma": s["sigma_Nm"], "k_l": s["k_l"],
            "mu_l": s["mu_l"], "cp_l": s["cp_l_kJkgK"] * 1e3}


def t_sat(p_bar: float) -> float:
    """Saturation temperature (C) at p_bar by linear interpolation in the
    NIST saturation points of the overlay (1.5-2.0 bar)."""
    t = R("ch21_water.sat_curve")
    return float(np.interp(p_bar, t["p_bar"], t["T_C"]))


# ------------------------------------------------------ hand-over readers

def read_kv(rel_path: str, key: str) -> float:
    """First number after the dotted leader of the line starting with key."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                m = re.search(r"\.{2,}\s*([-+0-9.eE]+)", line[len(key):])
                if m:
                    return float(m.group(1))
    raise KeyError(f"{key!r} not found in {rel_path}")


def _handover(ch: int) -> dict | None:
    path = os.path.join(ROOT, f"companion/ch{ch:02d}/expected/handover.json")
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    return None


def geometry() -> dict:
    """Benchmark channel geometry (TECDOC-233 F-0, TECDOC-643 G-0/G-1)."""
    w_m, h_m = (float(v) for v in R("hrr.meat").split(" x ")[1:])
    g = R("hrr.water_channel") * 1e-3
    w = R("hrr_safety13.channel_inner_width_mm") * 1e-3
    ch = model.channel(g, w, heated_width=w_m * 1e-3)
    ch.update({"gap": g, "width": w, "meat_width": w_m * 1e-3,
               "H": h_m * 1e-3, "n_plates": R("hrr_safety13.plates_total")})
    return ch


def v551() -> float:
    """Simplest channel velocity: all 1000 m3/h through 551 channels of the
    benchmark size (Chapter 13's A-240 estimate)."""
    g = geometry()
    return R("hrr.coolant_flow") / 3600.0 / (g["n_plates"] * g["A"])


def ch20() -> dict:
    """Chapter 20 owns the channel flow and pressure (D-908): velocity in an
    inner channel of a standard element, pressures at the channel inlet,
    midplane and outlet, and the hot-channel flow ratio for the teaching
    gap tolerance, read BY NAME from companion/ch20/expected/handover.json.
    Without the hand-over: PROVISIONAL 551-channel velocity, 1.7 bar."""
    ho = _handover(20)
    if ho is not None and "v_channel_m_s" in ho:
        return {"v": ho["v_channel_m_s"], "p_in": ho["p_channel_inlet_Pa"] / 1e5,
                "p_mid": ho["p_midplane_Pa"] / 1e5, "p_out": ho["p_channel_outlet_Pa"] / 1e5,
                "flow_ratio_gap": ho.get("flow_ratio_hot"),
                "rise_factor_gap": ho.get("coolant_rise_factor_hot"),
                "velocity_ratio_gap": ho.get("velocity_ratio_hot"),
                "gap_tol_mm": ho.get("gap_tolerance_mm"),
                "bypass": ho.get("bypass_fraction"), "v_outer": ho.get("v_outer_channel_m_s"),
                "v_ctl": ho.get("v_ctl_fuel_channel_m_s"), "dp_channel_Pa": ho.get("dp_channel_Pa"),
                "source": "Ch 20 hand-over"}
    p0 = R("hrr.inlet_pressure")
    return {"v": v551(), "p_in": p0, "p_mid": p0, "p_out": p0, "flow_ratio_gap": None,
            "rise_factor_gap": None, "velocity_ratio_gap": None, "gap_tol_mm": None,
            "bypass": 0.0, "v_outer": None, "v_ctl": None, "dp_channel_Pa": None,
            "source": "provisional (to be replaced by Ch 20 by name)"}


def p_linear(p_in: float, p_b: float, z_b: float):
    """Linear pressure (bar) along the channel: p_in at z = 0 (heated
    inlet) and p_b at z = z_b (Chapter 20 gives the midplane, z_b = H/2)."""
    return lambda z: p_in + (p_b - p_in) * z / z_b


def ch19() -> dict:
    """Heat source: fraction of the power deposited in the fuel and the
    axial shape. PROVISIONAL until companion/ch19/expected/
    handover_ch21.json exists: f_d = benchmark (ANL) 4.5 % direct heating
    of the water; axial shape = chopped cosine whose peak/mean equals the
    benchmark axial hot-channel factor 1.5."""
    ho = _handover(19)
    g = geometry()
    if ho is not None and "deposit_share_plate" in ho:
        spec = ho["plates"]["spec hot plate"]
        return {"fuel_fraction": ho["deposit_share_plate"], "He": spec["Ht_m"],
                "Fz_spec": spec["F_z"], "Ht_cosine": ho["Ht_m"],
                "Fz_cosine": ho["F_z_cosine"], "source": "Ch 19 hand-over"}
    return {"fuel_fraction": 1.0 - R("hrr_safety13.moderator_direct_heating"),
            "He": model.cosine_he(R("hrr.hcf_axial"), g["H"]),
            "source": "provisional (to be replaced by Ch 19 by name)"}


def ch15_rl() -> float:
    """Chapter 15's model radial x local factor of the limiting element
    (read by name; used for comparison only)."""
    return read_kv("companion/ch15/expected/l_margin.txt", "limiting element")


# ------------------------------------------------------- reference state

def _eta() -> float:
    try:
        return R("ch21_corr.whittle_forgan")["eta"]
    except KeyError:
        return 25.0


def reference(**over) -> dict:
    """Nominal inputs of the hot-channel teaching model. Keyword arguments
    override any entry (T_in, flow_frac, power_frac, p_bar, F_RL, F_z, F_E,
    F_flow, F_film, h_corr, eta)."""
    g = geometry()
    s = {
        "P": R("hrr.power") * 1e6, "Q": R("hrr.coolant_flow") / 3600.0,
        "T_in": R("hrr.inlet_temperature"), "p_bar": R("hrr.inlet_pressure"),
        "F_RL": R("hrr.hcf_radial_local"), "F_z": R("hrr.hcf_axial"),
        "F_E": R("hrr.hcf_engineering"), "F_flow": 1.0, "F_film": 1.0,
        "power_frac": 1.0, "flow_frac": 1.0, "h_corr": "DB",
        "eta": _eta(),
        "fuel_fraction": ch19()["fuel_fraction"], "He": ch19()["He"],
        "v_nom": ch20()["v"], "geom": g,
        "p_profile": p_linear(ch20()["p_in"], ch20()["p_mid"], g["H"] / 2),
    }
    s.update(over)
    return s


def h_coeff(corr: str, re: float, pr: float, k: float, dh: float,
            mu_b: float | None = None, mu_w: float | None = None) -> float:
    if corr == "DB":
        nu = model.nu_dittus_boelter(re, pr)
    elif corr == "ST":
        nu = model.nu_sieder_tate(re, pr, mu_b, mu_w)
    elif corr == "GN":
        nu = model.nu_gnielinski(re, pr)
    elif corr == "RULE":
        # lesson c-limits selection rule (model.nu_rule)
        nu_lam = model.NU_LAM_UHF_2SIDES * dh / geometry()["Dh_slit"]
        nu = model.nu_rule(re, pr, nu_lam)
    else:
        raise ValueError(corr)
    return model.h_from_nu(nu, k, dh)


def hot_channel(s: dict, n: int = 241, r: float = 1.0) -> dict:
    """Temperatures along the hot channel (inlet at z = 0, flow downward).
    r multiplies the power (margins). Heat flux at the wall:
    q''(z) = r P_frac (fuel fraction) P / A_heat * F_RL F_E * shape(z) with
    shape mean 1 and peak F_z; coolant rise: all of the plate power
    (fuel + direct heating of this channel's water) times F_RL F_E, divided
    by the hot-channel flow (nominal x flow_frac / F_flow).
    Film drop multiplied by F_film. Properties at the local bulk
    temperature (wall viscosity for Sieder-Tate at the wall)."""
    g = s["geom"]
    P = s["P"] * s["power_frac"] * r
    n_pl = g["n_plates"]
    A_heat = n_pl * 2 * g["meat_width"] * g["H"]
    q_mean = s["fuel_fraction"] * P / A_heat
    f_hot = s["F_RL"] * s["F_E"]
    v = s["v_nom"] * s["flow_frac"] / s["F_flow"]
    rho_in = props(s["T_in"], "rho")
    mdot = rho_in * v * g["A"]                       # hot-channel mass flow
    cp_in = props(s["T_in"] + 5.0, "cp")
    P_ch = P / n_pl * f_hot                          # all heat to this channel
    dT_rise = P_ch / (mdot * cp_in)
    he = s["He"]
    zs = [g["H"] * i / (n - 1) for i in range(n)]
    out = {k: [] for k in ("z", "q", "Tb", "Tw", "h", "Re", "Pr", "TONB",
                           "dT_onb", "p", "Tsat")}
    for z in zs:
        q = q_mean * f_hot * model.flux_shape(z, g["H"], he)
        Tb = s["T_in"] + dT_rise * model.rise_fraction(z, g["H"], he)
        rho, mu, k, cp = (props(Tb, x) for x in ("rho", "mu", "k", "cp"))
        vz = mdot / (rho * g["A"])
        re = model.reynolds(rho, vz, g["Dh"], mu)
        pr = model.prandtl(cp, mu, k)
        if s["h_corr"] == "ST":
            Tw = Tb + q / h_coeff("DB", re, pr, k, g["Dh"])
            for _ in range(30):
                h = h_coeff("ST", re, pr, k, g["Dh"], mu, props(Tw, "mu"))
                Tw = Tb + s["F_film"] * q / h
        else:
            h = h_coeff(s["h_corr"], re, pr, k, g["Dh"])
            Tw = Tb + s["F_film"] * q / h
        if s.get("p_profile") is None:
            p, Ts = s["p_bar"], R("water13.t_sat_C")
        else:
            p = s["p_profile"](z)
            Ts = t_sat(p)
        dTo = model.bergles_rohsenow_dT(q, p) if q > 0 else 0.0
        for key, val in (("z", z), ("q", q), ("Tb", Tb), ("Tw", Tw), ("h", h),
                         ("Re", re), ("Pr", pr), ("TONB", Ts + dTo),
                         ("dT_onb", dTo), ("p", p), ("Tsat", Ts)):
            out[key].append(val)
    out.update({"q_mean": q_mean, "dT_rise": dT_rise, "mdot": mdot, "v": v,
                "T_out": s["T_in"] + dT_rise, "P_ch": P_ch})
    return out


def onb_margin_K(prof: dict) -> float:
    """Smallest T_ONB - T_w along the channel (K)."""
    return min(a - b for a, b in zip(prof["TONB"], prof["Tw"]))


def onb_power_ratio(s: dict) -> float:
    """Power multiplier at which the wall first reaches T_ONB somewhere."""
    return model.bisect(lambda r: onb_margin_K(hot_channel(s, r=r)), 0.5, 20.0, tol=1e-6)


def sources() -> dict:
    return {"Ch 19": ch19()["source"], "Ch 20": ch20()["source"]}


# ------------------------------------------- factors on the nominal hot plate

def factored(s: dict, Fq: float, Fbulk: float, Ffilm: float, r: float = 1.0,
             n: int = 241) -> dict:
    """PLTEMP option-2 style (Olson and Kalimullah 2015, Eqs. 6-9): the hot
    plate WITHOUT the engineering factor (F_E = 1) gives the operating
    profiles T_b,op and T_w,op; the hot channel is then
    T_b = T_in + Fbulk (T_b,op - T_in), T_w = T_b + Ffilm (T_w,op - T_b,op),
    q'' = Fq q''_op, with the operating film drop q''_op / h evaluated at the
    hot-channel bulk temperature. r multiplies the power."""
    s0 = dict(s, F_E=1.0)
    p = hot_channel(s0, n=n, r=r)
    out = {k: [] for k in ("z", "q", "Tb", "Tw", "TONB", "Tsat", "p")}
    g = s["geom"]
    for k in range(n):
        Tb = s["T_in"] + Fbulk * (p["Tb"][k] - s["T_in"])
        # h at the hot-channel bulk temperature (same mass flux), so that
        # Fq = Fbulk = Ffilm = F_E reproduces hot_channel() exactly
        rho, mu, kk, cp = (props(Tb, x) for x in ("rho", "mu", "k", "cp"))
        re = model.reynolds(rho, p["mdot"] / (rho * g["A"]), g["Dh"], mu)
        h = h_coeff(s["h_corr"] if s["h_corr"] != "ST" else "DB", re,
                    model.prandtl(cp, mu, kk), kk, g["Dh"])
        Tw = Tb + Ffilm * p["q"][k] / h
        q = Fq * p["q"][k]
        TONB = p["Tsat"][k] + (model.bergles_rohsenow_dT(q, p["p"][k]) if q > 0 else 0.0)
        for key, val in (("z", p["z"][k]), ("q", q), ("Tb", Tb), ("Tw", Tw),
                         ("TONB", TONB), ("Tsat", p["Tsat"][k]), ("p", p["p"][k])):
            out[key].append(val)
    out["T_out"] = out["Tb"][-1]
    out["v"] = p["v"]
    out["dT_rise"] = out["T_out"] - s["T_in"]
    return out


def ratios(s: dict, Fq: float, Fbulk: float, Ffilm: float) -> dict:
    """ONB power ratio, OFI power ratio (Whittle-Forgan, eta of s) and the
    CHF ratios (Mirshak with heated-exit subcooling and Sudo-Kaminaga, both
    against the peak heat flux) for one set of hot-channel factors."""
    g = s["geom"]
    p = factored(s, Fq, Fbulk, Ffilm)
    onb = model.bisect(lambda r: min(a - b for a, b in zip(
        factored(s, Fq, Fbulk, Ffilm, r=r)["TONB"], factored(s, Fq, Fbulk, Ffilm, r=r)["Tw"])),
        0.3, 20.0, tol=1e-5)
    R_wf = model.whittle_forgan_R(g["Dhe"], g["H"], s["eta"])
    ts_out = p["Tsat"][-1]
    ofi = model.ofi_power_ratio(p["dT_rise"], s["T_in"], ts_out, R_wf)
    qmax = max(p["q"])
    sat = sat_props()
    dT_sub_out = ts_out - p["T_out"]
    q_m = model.chf_mirshak(p["v"], dT_sub_out, p["p"][-1])
    rho_in = props(s["T_in"], "rho")
    G = rho_in * p["v"]
    lam = model.laplace_length(sat["sigma"], sat["rho_l"], sat["rho_v"])
    sk = model.chf_sudo_kaminaga(G, ts_out - s["T_in"], dT_sub_out, sat["cp_l"], lam,
                                 sat["rho_l"], sat["rho_v"], sat["h_fg"], g["A"],
                                 g["Ph"] * g["H"], g["width"], downward=True)
    return {"onb": onb, "ofi": ofi, "R_wf": R_wf, "chfr_m": q_m / qmax,
            "chfr_sk": sk["q_chf"] / qmax, "q_m": q_m, "q_sk": sk["q_chf"], "sk": sk,
            "qmax": qmax, "T_out": p["T_out"], "Tw_max": max(p["Tw"]),
            "gap": min(a - b for a, b in zip(p["TONB"], p["Tw"])), "dT_sub_out": dT_sub_out}


def sat_props() -> dict:
    return sat()


def chf_at(s: dict, Fq: float, Fbulk: float, Ffilm: float, r: float) -> dict:
    """Mirshak and Sudo-Kaminaga CHF of the hot channel with the power
    multiplied by r (flow and inlet temperature fixed), and the peak flux."""
    g = s["geom"]
    p = factored(s, Fq, Fbulk, Ffilm, r=r)
    ts_out = p["Tsat"][-1]
    dT_sub_out = ts_out - p["T_out"]
    sat = sat_props()
    lam = model.laplace_length(sat["sigma"], sat["rho_l"], sat["rho_v"])
    G = props(s["T_in"], "rho") * p["v"]
    sk = model.chf_sudo_kaminaga(G, ts_out - s["T_in"], max(dT_sub_out, 0.0), sat["cp_l"],
                                 lam, sat["rho_l"], sat["rho_v"], sat["h_fg"], g["A"],
                                 g["Ph"] * g["H"], g["width"], downward=True)
    return {"q_m": model.chf_mirshak(p["v"], max(dT_sub_out, 0.0), p["p"][-1]),
            "q_sk": sk["q_chf"], "sk": sk, "qmax": max(p["q"]),
            "dT_sub_out": dT_sub_out}


def chf_power_ratios(s: dict, Fq: float, Fbulk: float, Ffilm: float) -> dict:
    """Power ratio to CHF (q_CHF(r) = q_max(r)) for each correlation, and the
    power ratio at which the hot-channel outlet reaches saturation (the
    Mirshak data contain subcooled exits only, so its ratio is capped there)."""
    r_sat = model.bisect(lambda r: chf_at(s, Fq, Fbulk, Ffilm, r)["dT_sub_out"], 0.5, 20.0,
                         tol=1e-6)
    out = {"r_sat": r_sat}
    for key in ("q_m", "q_sk"):
        f = lambda r, k=key: (lambda d: d[k] - d["qmax"])(chf_at(s, Fq, Fbulk, Ffilm, r))
        out[key] = model.bisect(f, 0.5, r_sat, tol=1e-6) if f(r_sat) < 0 else None
    return out
