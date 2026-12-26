"""The teaching capsule of Chapter 23 and its temperature chain:
coolant -> film -> Al wall (own source) -> gas gap (jump, radiation, contact)
-> target surface -> centre (kappa(T) by the Kirchhoff integral).
Used by lessons g-chain, f-*, e-*, and WE 23-1, 23-2, 23-3, 23-5, 23-6."""
from __future__ import annotations

import math

import numpy as np

from common import atomic_weight, d23, data, model, prop, t23, water_props

T0K = model.T0_K
GAS_M = {"He": "He", "Ar": "Ar", "N2": "N"}


def gas_k(gas: str, t_k: float) -> float:
    g = d23()["gases"]
    return float(np.interp(t_k, g["T_K"], g[gas]["k_W_mK"]))


def gas_mu(gas: str, t_k: float) -> float:
    g = d23()["gases"]
    return float(np.interp(t_k, g["T_K"], g[gas]["mu_Pa_s"]))


def gas_molar(gas: str) -> float:
    return (2 if gas == "N2" else 1) * atomic_weight(GAS_M[gas]) / 1000.0


def gas_gamma(gas: str) -> float:
    return 1.4 if gas == "N2" else 5.0 / 3.0


def accommodation(gas: str) -> float:
    return float(t23("gap_gas")["acc_" + gas])


def oxide_kappa(name: str, t_c: float, gas: str = "He") -> float:
    """Effective conductivity of the pressed oxide at t_c (C): dense value
    with a linear temperature slope (A-447), Maxwell-Eucken porosity with the
    fill gas in the pores."""
    tp = data.reg("ch23.target_props")
    porosity = 1.0 - float(t23("targets")[name]["rel_density"])
    if name == "Lu2O3":
        k0, beta = prop("Lu2O3", "kappa"), -0.03 / prop("Lu2O3", "kappa")
    else:
        k0, beta = float(tp[name]["kappa_dense_W_mK"]), float(tp[name]["beta_per_K"])
    ks = max(k0 * (1.0 + beta * (t_c - 26.85)), 0.05 * k0)
    return model.porosity_maxwell_eucken(ks, porosity, gas_k(gas, t_c + T0K))


def target_kappa(name: str, t_c: float, gas: str = "He") -> float:
    if name == "Cu":
        return prop("Cu", "kappa")
    return oxide_kappa(name, t_c, gas)


def centre_from_kirchhoff(kfun, t_s: float, q1: float, n: int = 4000) -> float:
    """Solve int_{T_s}^{T_c} kappa(T) dT = q'/(4 pi) for T_c (eq-ch23-kirchhoff)."""
    target = q1 / (4.0 * math.pi)
    t, acc, dt = t_s, 0.0, 0.25
    while acc < target:
        k1 = kfun(t)
        k2 = kfun(t + dt)
        step = 0.5 * (k1 + k2) * dt
        if acc + step >= target:
            return t + dt * (target - acc) / step
        acc += step
        t += dt
    return t


def coolant(v: float, r_o: float, gap: float, t_b: float) -> dict:
    w = water_props(t_b)
    d_h = model.hydraulic_diameter_annulus(r_o, r_o + gap)
    h, re, pr, nu = model.h_convection(w["rho"], v, d_h, w["mu"], w["cp"], w["k"])
    area = math.pi * ((r_o + gap) ** 2 - r_o ** 2)
    return {"h": h, "Re": re, "Pr": pr, "Nu": nu, "D_h": d_h, "mdot": w["rho"] * v * area,
            "props": w}


def h_gap(gas: str, delta_m: float, t1_c: float, t2_c: float, r_t: float, r_w: float,
          eps_t: float, eps_w: float, h_contact: float = 0.0,
          p_pa: float = 1.0e5) -> dict:
    """Gap conductance h = h_gas + h_rad + h_contact referred to the target
    surface. Gas properties at the mean gap temperature."""
    tm = 0.5 * (t1_c + t2_c) + T0K
    kg = gas_k(gas, tm)
    g = model.jump_distance(kg, tm, p_pa, gas_molar(gas), accommodation(gas), gas_gamma(gas))
    hg = model.h_gas(kg, delta_m, g, g)
    e = model.eps_effective(eps_t, eps_w, r_t, r_w)
    hr = model.h_radiation(e, t1_c + T0K, t2_c + T0K)
    return {"h": hg + hr + h_contact, "h_gas": hg, "h_rad": hr, "g": g, "k_g": kg, "eps": e,
            "T_m": tm}


def uniform(src: dict) -> dict:
    """The same sources with the heat spread evenly through each pellet (for
    the checks against finite volumes, which take a uniform source)."""
    return {**src, "targets": {k: {**v, "f_c": 1.0} for k, v in src["targets"].items()}}


def chain(name: str = "TeO2", q_w_g: float | None = None, gas: str | None = None,
          gap_mm: float | None = None, v: float | None = None, expansion: bool = False,
          kappa_const: bool = False, h_scale: float = 1.0, hgap_scale: float = 1.0, t_b: float | None = None,
          src: dict | None = None, wall_q3: float | None = None) -> dict:
    """Steady temperature chain of one capsule (SI internally; returns C)."""
    from homayoun.chapters import load   # by chapter: Chapter 34 has an l_source.py too
    sources = load(23, "l_source").sources
    if src is None:
        src = sources()
    tg = src["targets"][name]
    cap = t23("capsule")
    surf = t23("surfaces")
    flow = t23("flow")
    gas = gas or cap["fill_gas"]
    gap0 = (gap_mm if gap_mm is not None else float(cap["gap_mm"])) / 1000.0
    v = v if v is not None else float(flow["v_m_s"])
    t_b = t_b if t_b is not None else float(flow["t_bulk_C"])
    r_t = tg["r"] / 100.0
    t_w = float(cap["wall_mm"]) / 1000.0
    q = tg["q"] if q_w_g is None else q_w_g
    q3 = q * tg["rho"] * 1.0e6
    q1 = q3 * math.pi * r_t ** 2
    f_c = tg.get("f_c", 1.0)                      # the source is not uniform inside the pellet
    w3 = (src["wall"]["q3"] * 1.0e6) if wall_q3 is None else wall_q3
    k_w = prop("Al6061", "kappa")
    eps_t = surf["eps_metal_target"] if name == "Cu" else surf["eps_oxide"]
    delta = gap0
    t_s, t_wi = t_b + 50.0, t_b + 5.0
    al_t = (prop("Cu", "alpha_L") if name == "Cu" else
            (prop("Lu2O3", "alpha_L") if name == "Lu2O3"
             else float(data.reg("ch23.target_props")[name]["alpha_L"])))
    al_w = prop("Al6061", "alpha_L")
    t_as = float(cap["t_assembly_C"])
    for _ in range(200):
        r_i = r_t + delta
        r_o = r_i + t_w
        q1_w = w3 * math.pi * (r_o ** 2 - r_i ** 2)
        cool = coolant(v, r_o, float(cap["guide_gap_cm"]) / 100.0, t_b)
        h = cool["h"] * h_scale
        t_wo = t_b + (q1 + q1_w) / (2 * math.pi * r_o * h)
        t_wi = t_wo + model.shell_with_source_dt(w3, r_i, r_o, k_w, q1)
        hg = h_gap(gas, delta, t_s, t_wi, r_t, r_i, eps_t, surf["eps_al_wall"],
                   surf["h_contact_W_m2K"]) if delta > 0 else {"h": 1e9, "h_gas": 1e9,
                                                                "h_rad": 0.0, "g": 0.0,
                                                                "k_g": 0.0, "eps": 0.0, "T_m": 0}
        t_s_new = t_wi + q1 / (2 * math.pi * r_t * hg["h"] * hgap_scale)
        if kappa_const:
            k_c = target_kappa(name, 0.5 * (t_s_new + t_s_new + 100), gas)
            t_c = t_s_new + f_c * q1 / (4 * math.pi * k_c)
        else:
            t_c = centre_from_kirchhoff(lambda tt: target_kappa(name, tt, gas), t_s_new, f_c * q1)
        new_delta = delta
        if expansion:
            t_avg_t = t_s_new + 0.5 * (t_c - t_s_new)
            t_avg_w = 0.5 * (t_wi + t_wo)
            new_delta = model.gap_after_expansion(gap0, r_t, al_t, t_avg_t - t_as,
                                                  r_t + gap0, al_w, t_avg_w - t_as)
        conv = abs(t_s_new - t_s) < 1e-6 and abs(new_delta - delta) < 1e-12
        t_s = t_s_new
        delta = 0.5 * (delta + new_delta) if expansion else delta
        if conv:
            break
    return {"name": name, "gas": gas, "q": q, "q3": q3, "q1": q1, "q1_w": q1_w,
            "r_t": r_t, "r_i": r_i, "r_o": r_o, "delta": delta, "t_b": t_b, "t_wo": t_wo,
            "t_wi": t_wi, "t_s": t_s, "t_c": t_c, "h": h, "cool": cool, "gap": hg,
            "k_w": k_w, "f_c": f_c,
            "k_t_avg": f_c * q1 / (4 * math.pi * (t_c - t_s)) if t_c > t_s else 0.0}
