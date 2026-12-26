"""Chapter 20: how far the chosen relations lean, and in which direction.

Friction of a flat channel against the round tube, warmer water at the wall,
the contraction coefficient, a channel that is narrow over a part of its
length only, the warming of the narrow channel in kelvin, the one-unknown
method by hand and the ANL comparison with one constant.

    python companion/ch20/lessons_bias.py
"""
from __future__ import annotations

import json
import math
import os

import common as c
from common import model as m
from homayoun.report import ROOT, Report

OUT = "companion/ch20/expected/"


def core_with(friction=1.0, contraction=None):
    """The nominal network with every turbulent friction factor multiplied by
    `friction` and, if given, another law K(sigma) for both contractions
    (box to channels, box to nozzle). Returns (core loss, inner velocity)."""
    old_f, old_k = m.f_blasius, m.k_contraction
    try:
        m.f_blasius = lambda re: friction * old_f(re)
        if contraction:
            m.k_contraction = contraction
        res = c.core()
        return res["dp"], inner(res)
    finally:
        m.f_blasius, m.k_contraction = old_f, old_k


def k_handbook(sigma):
    """0.5 (1 - sigma)^(3/4), the usual engineering fit (handbook not opened)."""
    return 0.5 * (1 - sigma) ** 0.75


def inner(res):
    w = res["w"]
    return res["std"].channels[0].velocity(res["dpc_std"], w["rho"], w["mu"])


def friction_bias(r):
    base = c.core()
    w = base["w"]
    v = inner(base)
    dh = m.slot_dh(c.WIDTH, c.GAP)
    re = m.reynolds(w["rho"], v, dh, w["mu"])
    f_b = m.f_blasius(re)
    re_g = m.reynolds(w["rho"], v, c.GAP, w["mu"])
    f_dean = 4 * 0.073 * re_g ** -0.25
    f_dean2 = 4 * 0.073 * (re / 2) ** -0.25
    f_le = m.f_colebrook(re * m.laminar_equivalent_factor(c.GAP / c.WIDTH))[0]
    r.line("Friction of a flat channel against the round tube, network velocity")
    r.kv("Re on D_h", re, ".0f")
    r.kv("Blasius on D_h", f_b, ".5f")
    r.kv("Colebrook on D_le, ratio to Blasius", f"{f_le:.5f}  {f_le/f_b:.4f}")
    r.kv("Dean 1978, Re on g, ratio", f"{f_dean:.5f}  {f_dean/f_b:.4f}")
    r.kv("Dean 1978, Re on D_h/2, ratio", f"{f_dean2:.5f}  {f_dean2/f_b:.4f}")
    with open(os.path.join(ROOT, "companion/ch19/expected/handover.json"),
              encoding="utf-8") as fh:
        h19 = json.load(fh)
    t_b = h19["T_in_C"] + 0.5 * h19["mean_channel_rise_K"]
    t_w = t_b + h19["qpp_mean_W_m2"] / h19["h_W_m2K"]
    ratio = c.water(t_b)["mu"] / c.water(t_w)["mu"]
    fw = (7 - ratio) / 6
    r.kv("mean water, mean wall temperature (C)", f"{t_b:.2f}  {t_w:.2f}")
    r.kv("mu water / mu wall, Petukhov factor (7 - ratio)/6", f"{ratio:.4f}  {fw:.4f}")
    r.line()
    r.line("Core loss with the friction multiplied (kPa), velocity of the inner channel")
    for name, k, ki in (("base", 1.0, None), ("shape, +6 %", f_le / f_b, None),
                        ("shape, Dean", f_dean / f_b, None), ("shape, +10 %", 1.10, None),
                        ("warm wall", fw, None),
                        ("shape +6 % and warm wall", f_le / f_b * fw, None),
                        ("shape +10 % and warm wall", 1.10 * fw, None),
                        ("contractions 0.5 (1 - s)^(3/4)", 1.0, k_handbook)):
        dp, vel = core_with(k, ki)
        r.kv(f"  {name}: dp, change, v",
             f"{dp/1e3:.3f}  {(dp-base['dp'])/1e3:+.2f}  {vel:.4f}")
    r.kv("K_in from the fit, 0.5 (1 - sigma)^(3/4)",
         f"{m.k_contraction(base['sig_std']):.4f}  {k_handbook(base['sig_std']):.4f}")
    r.kv("K_in from the fit, very small opening", m.k_contraction(0.0), ".4f")


def weisbach_table(r):
    sig = [k / 10 for k in range(1, 11)]
    cc = c.reg("hyd20.weisbach_table")["cc"]
    r.line()
    r.line("Weisbach's table against the fit 0.63 + 0.37 sigma^3")
    r.kv("largest difference", max(abs(m.cc_weisbach(s) - x) for s, x in zip(sig, cc)), ".4f")


def local_narrowing(r):
    """Fixed pressure difference; the channel is narrower by a small fraction
    over a part of its length only (friction ~ Q^1.75 g^-3 over that part)."""
    base = c.core()
    w = base["w"]
    ch = base["std"].channels[0]
    v = inner(base)
    F = ch.f(v, w["rho"], w["mu"]) * ch.L / ch.dh
    K = ch.k_in + ch.k_out
    s = 3 * F / (1.75 * F + 2 * K)
    r.line()
    r.line("Channel narrow over a part of its length: our estimate")
    r.kv("F = f L / D_h, K = K_in + K_out", f"{F:.3f}  {K:.4f}")
    r.kv("flow: dQ/Q = -s (part/L) dg/g, s", s, ".3f")
    for part in (0.04, 0.07, 0.133, 0.40, c.L_CH):
        x = s * part / c.L_CH
        r.kv(f"  {part*100:4.1f} cm: flow lost, water there (parts of dg/g)",
             f"{x:.2f}  {1-x:+.2f}")
    r.kv("no change of velocity at (cm)", c.L_CH / s * 100, ".1f")


def degrees(r):
    with open(os.path.join(ROOT, "companion/ch19/expected/handover.json"),
              encoding="utf-8") as fh:
        rise = json.load(fh)["mean_channel_rise_K"]
    with open(os.path.join(ROOT, "companion/ch20/expected/handover.json"),
              encoding="utf-8") as fh:
        fb = json.load(fh)["coolant_rise_factor_hot"]
    r.line()
    r.line("Bahram's channel in kelvin")
    r.kv("mean channel (Ch 19), narrow channel (K)", f"{rise:.2f}  {rise*fb:.2f}")


def one_unknown(r):
    """Lesson e-network: two paths with power laws, 40 m3/h together."""
    base = c.core()
    w = base["w"]
    dp0 = base["dp"] / 1e3
    q1, q2 = base["q_std"] * 3600, base["flows"][2] * 3600
    ch = base["std"].channels[0]
    parts = base["std"].split(base["dp"], w["rho"], w["mu"])
    F = ch.f(inner(base), w["rho"], w["mu"]) * ch.L / ch.dh
    share = F * m.dyn(w["rho"], inner(base)) / base["dp"]
    n = share * 1.75 + (1 - share) * 2
    r.line()
    r.line("One unknown by hand: Q1 = q1 (dp/dp0)^(1/n), Q2 = q2 (dp/dp0)^(1/2)")
    r.kv("dp0 (kPa), q1, q2 (m3/h)", f"{dp0:.2f}  {q1:.2f}  {q2:.3f}")
    r.kv("friction share, exponent n", f"{share:.3f}  {n:.3f}")
    for dp in (20.0, 30.0, 25.0, 22.5, 21.25, 22.06):
        a, b = q1 * (dp / dp0) ** (1 / 1.83), q2 * (dp / dp0) ** 0.5
        r.kv(f"  {dp:5.2f} kPa: Q1, Q2, sum", f"{a:.2f}  {b:.2f}  {a+b:.2f}")
    assert abs(parts[0] - base["q_std"]) < 1e-9


def anl_constant(r):
    a, rows = c.reg("hyd20.anl_th_10mw"), c.reg("hyd20.anl_th_rows")
    g, W, L = a["channel_mm"] * 1e-3, a["channel_width_cm"] * 1e-2, a["Lc_cm"] * 1e-2
    de = 2 * g / (1 + g / W)
    r.line()
    r.line("ANL rows: K_in + K_out that reproduces each printed loss")
    ks = []
    for v, dp in zip(rows["v_ms"], rows["dp_bar"]):
        ks.append(dp * 1e5 / m.dyn(a["rho"], v)
                  - m.f_blasius(a["rho"] * v * de / a["mu"]) * L / de)
    mean = sum(ks) / len(ks)
    r.kv("per row, mean", "  ".join(f"{k:.3f}" for k in ks) + f"  {mean:.3f}")
    for v, dp in zip(rows["v_ms"], rows["dp_bar"]):
        calc = (mean + m.f_blasius(a["rho"] * v * de / a["mu"]) * L / de) * m.dyn(a["rho"], v) / 1e5
        r.kv(f"  v {v}: with the mean, printed (bar)", f"{calc:.4f}  {dp:.3f}")
    r.kv("ours: 0.5 + (1 - sigma)^2", 0.5 + m.k_expansion(a["plates"] * g / 8.0e-2), ".3f")


def unbonded(r):
    """Miller velocity of fully separated layers, clamped and simple edges."""
    al = c.reg("hyd20.al6061")
    rho = c.props()["rho"]
    x = (2 * c.T_CLAD ** 3 + c.T_MEAT ** 3) / c.T_PLATE ** 3
    x0 = 2 * c.T_CLAD ** 3 / c.T_PLATE ** 3
    v = m.miller_velocity(al["E_GPa"] * 1e9, c.T_PLATE, c.GAP, c.WIDTH, rho, al["nu"])
    r.line()
    r.line("Miller velocity when nothing holds the layers together (m/s)")
    r.kv("stiffness share of the claddings alone, of all layers", f"{x0:.4f}  {x:.4f}")
    r.kv("claddings alone: clamped, simple edges",
         f"{v*math.sqrt(x0):.2f}  {v*math.sqrt(x0/6):.2f}")


if __name__ == "__main__":
    r = Report()
    friction_bias(r)
    weisbach_table(r)
    local_narrowing(r)
    degrees(r)
    one_unknown(r)
    anl_constant(r)
    unbonded(r)
    r.save(OUT + "l_bias.txt")
