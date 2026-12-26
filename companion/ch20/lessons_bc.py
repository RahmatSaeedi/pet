"""Chapter 20, lesson groups b and c: geometry, Bernoulli, energy, laminar
flow, friction factor, developing flow. One output file per lesson.

    python companion/ch20/lessons_bc.py
"""
from __future__ import annotations

import math

import common as c
from common import model as m
from homayoun.report import Report, write_csv

OUT = "companion/ch20/expected/"


def geometry():
    r = Report()
    w38 = c.water(c.T_IN)
    a = m.slot_area(c.WIDTH, c.GAP)
    p = m.slot_perimeter(c.WIDTH, c.GAP)
    dh = m.slot_dh(c.WIDTH, c.GAP)
    n = int(c.reg("hyd20.flow_channels_per_plate"))
    q = c.Q_NOM_M3H / 3600.0
    v0 = q / (n * a)
    re0 = m.reynolds(w38["rho"], v0, dh, w38["mu"])
    r.line("Lesson b-geometry: one HRR coolant channel and the 551-channel estimate")
    r.kv("channel width w (mm)", c.WIDTH * 1e3, ".2f")
    r.kv("channel gap g (mm)", c.GAP * 1e3, ".3f")
    r.kv("flow area A = w g (mm2)", a * 1e6, ".2f")
    r.kv("wetted perimeter 2(w+g) (mm)", p * 1e3, ".2f")
    r.kv("D_h = 4A/P (mm)", dh * 1e3, ".4f")
    r.kv("channels (one per fuel plate)", n, "d")
    r.kv("total channel area (m2)", n * a, ".5f")
    r.kv("water at 38 C: rho (kg/m3)", w38["rho"], ".2f")
    r.kv("mass flow W (kg/s)", c.W_NOM, ".2f")
    r.kv("flow per channel (m3/h)", c.Q_NOM_M3H / n, ".4f")
    r.kv("v0 = Q/(n A) (m/s)", v0, ".4f")
    r.kv("Re0 at 38 C", re0, ".0f")
    r.kv("transit time L/v0 (s)", c.L_CH / v0, ".4f")
    r.save(OUT + "l_geometry.txt")
    r = Report()
    r.line("Element flow areas (A-380)")
    stack = c.STACK_STD
    a_std = (c.N_PL_STD - 1) * a + c.WIDTH * c.OUTER_GAP
    r.kv("plate stack 23 t + 22 g (mm)", stack * 1e3, ".2f")
    r.kv("outer channel 81 - stack (mm)", c.OUTER_GAP * 1e3, ".3f")
    r.kv("standard element channel area (mm2)", a_std * 1e6, ".1f")
    r.kv("box area 66.5 x 80.5 (mm2)", c.BOX_AREA * 1e6, ".1f")
    r.kv("open fraction sigma (std)", a_std / c.BOX_AREA, ".4f")
    r.kv("cell fraction g/(g+t)", c.GAP / (c.GAP + c.T_PLATE), ".4f")
    r.kv("absorber slot 2g + t (mm)", c.SLOT_GAP * 1e3, ".3f")
    r.save(OUT + "l_geometry_el.txt")
    return v0, re0


def bernoulli(v0):
    r = Report()
    w = c.water(c.T_IN)
    rho = w["rho"]
    q_e = c.Q_NOM_M3H / 3600.0 / (c.N_STD + c.N_CTL)
    v_box = q_e / c.BOX_AREA
    dyn0 = m.dyn(rho, v0)
    dp_acc = 0.5 * rho * (v0 ** 2 - v_box ** 2)
    r.line("Lesson b-bernoulli: pressure change where the water speeds up")
    r.kv("element flow if equal (m3/h)", q_e * 3600, ".2f")
    r.kv("velocity in the end box (m/s)", v_box, ".4f")
    r.kv("velocity in a channel v0 (m/s)", v0, ".4f")
    r.kv("dynamic pressure in channel (Pa)", dyn0, ".1f")
    r.kv("ideal pressure fall box->channel (Pa)", dp_acc, ".1f")
    r.kv("hydrostatic rise over L (Pa)", rho * m.G * c.L_CH, ".1f")
    r.kv("hydrostatic rise over 1 m (Pa)", rho * m.G, ".1f")
    r.kv("head of 1 bar (m of water)", 1e5 / (rho * m.G), ".3f")
    r.save(OUT + "l_bernoulli.txt")
    return dyn0


def energy():
    r = Report()
    w = c.props()
    q = c.W_NOM / w["rho"]
    r.line("Lesson b-energy: pumping power and frictional heating")
    for dp in (25.0e3, 100.0e3):
        r.kv(f"hydraulic power Q dp, dp {dp/1e3:.0f} kPa (kW)", q * dp / 1e3, ".2f")
        r.kv(f"temperature rise dp/(rho cp) (K)", dp / (w["rho"] * w["cp"]), ".5f")
    r.kv("core heating P/(W cp) (K)", c.POWER / (c.W_NOM * w["cp"]), ".3f")
    r.save(OUT + "l_energy.txt")


def laminar(v0):
    r = Report()
    w = c.water(c.T_IN)
    g = c.GAP
    v = 0.05
    G = m.laminar_dpdx(w["mu"], v, g)
    re = m.reynolds(w["rho"], v, 2 * g, w["mu"])
    r.line("Lesson c-viscosity: laminar flow between plates, 38 C, v = 0.05 m/s")
    r.kv("mu at 38 C (Pa s)", w["mu"], ".4e")
    r.kv("dp/dx = 12 mu v / g^2 (Pa/m)", G, ".2f")
    r.kv("dp over 0.6 m (Pa)", G * 0.6, ".2f")
    r.kv("wall shear 6 mu v / g (Pa)", 6 * w["mu"] * v / g, ".4f")
    r.kv("Re on D_h = 2g", re, ".1f")
    r.kv("f = 96/Re", 96 / re, ".4f")
    fe = c.water(60.0)["mu"] / w["mu"]
    r.kv("mu(60 C)/mu(38 C)", fe, ".4f")
    r.kv("mu(20 C)/mu(38 C)", c.water(20.0)["mu"] / w["mu"], ".4f")
    r.save(OUT + "l_laminar.txt")


def friction(v0):
    r = Report()
    w = c.water(c.T_IN)
    dh = m.slot_dh(c.WIDTH, c.GAP)
    alpha = c.GAP / c.WIDTH
    re = m.reynolds(w["rho"], v0, dh, w["mu"])
    fl = m.fre_rect(alpha) / re
    fb = m.f_blasius(re)
    fc, it, hist = m.f_colebrook(re, 0.0, f0=0.02)
    eps = c.ch20("roughness")["illustrative_um"] * 1e-6
    fr = m.f_colebrook(re, eps / dh)[0]
    leq = m.laminar_equivalent_factor(alpha)
    fq = m.f_colebrook(re * leq)[0]
    dyn = m.dyn(w["rho"], v0)
    r.line("Lesson c-turbulent: friction factor of an HRR channel at v0, 38 C")
    r.kv("Re", re, ".0f")
    r.kv("Shah-London f Re (alpha)", m.fre_rect(alpha), ".3f")
    r.kv("laminar law (if it held) f", fl, ".5f")
    r.kv("Blasius 0.3164 Re^-0.25", fb, ".5f")
    r.kv("Colebrook smooth", fc, ".5f")
    r.kv("Colebrook, eps 1.5 um", fr, ".5f")
    r.kv("eps/D_h", eps / dh, ".2e")
    r.kv("laminar-equivalent D_le/D_h = 64/fRe", leq, ".4f")
    r.kv("Colebrook on Re_le", fq, ".5f")
    r.kv("ratio Blasius / laminar law", fb / fl, ".3f")
    r.line()
    r.line("Friction loss over the 0.625 m channel (Pa)")
    for name, f in (("laminar law", fl), ("Blasius", fb), ("Colebrook", fc),
                    ("rough 1.5 um", fr), ("laminar-equiv.", fq)):
        r.kv("  " + name, f * c.L_CH / dh * dyn, ".0f")
    r.line()
    r.line("Colebrook fixed point x = 1/sqrt(f), start f = 0.02")
    for k, x in enumerate(hist[:6]):
        r.line(f"  x{k} = {x:.6f}   f = {1/x**2:.6f}")
    r.kv("iterations to 1e-12", it, "d")
    r.line()
    r.line("1/7-power profile in a channel: u_max/v_mean = 8/7 = %.4f" % (8 / 7))
    r.save(OUT + "l_friction.txt")
    rows = []
    for k in range(0, 121):
        rr = 10 ** (3.0 + 2.0 * k / 120.0)
        lam = m.fre_rect(alpha) / rr
        row = [rr, lam if rr < 4000 else float("nan"),
               m.f_blasius(rr) if rr >= 3000 else float("nan"),
               m.f_colebrook(rr)[0] if rr >= 3000 else float("nan"),
               m.f_channel(rr, alpha)]
        rows.append(row)
    write_csv("diagrams/data/ch20-moody.csv", ["re", "lam", "blas", "cole", "chan"],
              [[x for x in row] for row in rows])
    return re, fb


def developing(v0):
    r = Report()
    w38, w = c.water(c.T_IN), c.props()
    dh = m.slot_dh(c.WIDTH, c.GAP)
    re = m.reynolds(w38["rho"], v0, dh, w38["mu"])
    t_out = c.T_IN + c.POWER / (c.W_NOM * w38["cp"])
    wo = c.water(t_out)
    r.line("Lesson c-developing: entrance length and property variation")
    r.kv("L/D_h of the channel", c.L_CH / dh, ".1f")
    for re_l in (326, 2000):
        r.kv(f"laminar entrance at Re {re_l} (m), part of channel",
             f"{m.entrance_length_laminar(re_l, dh):.4f}  "
             f"{m.entrance_length_laminar(re_l, dh)/c.L_CH:.3f}")
    r.kv("10 D_h and 60 D_h (mm)", f"{10*dh*1e3:.1f} / {60*dh*1e3:.1f}")
    r.kv("outlet temperature (C)", t_out, ".3f")
    r.kv("property temperature (C)", w["T"], ".3f")
    for lab, ww in (("inlet 38 C", w38), ("mean", w), ("outlet", wo)):
        v = v0 * w38["rho"] / ww["rho"]
        re_ = m.reynolds(ww["rho"], v, dh, ww["mu"])
        f = m.f_blasius(re_)
        dp = f * c.L_CH / dh * m.dyn(ww["rho"], v)
        r.kv(f"  {lab}: mu, Re, dp_f (Pa)", f"{ww['mu']:.4e} {re_:.0f} {dp:.0f}")
    r.save(OUT + "l_developing.txt")


if __name__ == "__main__":
    v0, re0 = geometry()
    bernoulli(v0)
    energy()
    laminar(v0)
    friction(v0)
    developing(v0)
