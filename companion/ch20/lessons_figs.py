"""Chapter 20: numbers and plot data that only the lessons use (no hand-over).

Velocity profiles, friction loss against water temperature, the flow of one
channel against its gap (the puzzle of page one), the scatter of the rise
factor, and the small hand calculations of the lessons.

    python companion/ch20/lessons_figs.py
"""
from __future__ import annotations

import math
import random

import common as c
from common import model as m
from homayoun.report import Report, write_csv

OUT = "companion/ch20/expected/"


def profiles():
    """Local over mean velocity across the gap: parabola and 1/7 power."""
    rows = []
    near = [0.0, 0.0005, 0.001, 0.002, 0.004, 0.007]
    pts = near + [k / 80.0 for k in range(1, 80)] + [1 - s for s in reversed(near)]
    for s in pts:
        half = 2 * min(s, 1 - s)
        rows.append([s, 6 * s * (1 - s), 8 / 7 * half ** (1 / 7)])
    write_csv("diagrams/data/ch20-profiles.csv", ["s", "lam", "turb"], rows)


def temperature():
    """Friction loss of a channel at fixed mass flow, against temperature."""
    q = c.Q_NOM_M3H / 3600.0 / 551 * c.water(c.T_IN)["rho"]      # kg/s
    dh = m.slot_dh(c.WIDTH, c.GAP)
    area = m.slot_area(c.WIDTH, c.GAP)
    rows = []
    for t in range(20, 62, 2):
        w = c.water(float(t))
        v = q / (w["rho"] * area)
        f = m.f_blasius(m.reynolds(w["rho"], v, dh, w["mu"]))
        rows.append([t, f * c.L_CH / dh * m.dyn(w["rho"], v) / 1e3])
    write_csv("diagrams/data/ch20-temp.csv", ["T", "dp"], rows)
    return rows


def gap_flow(r):
    """Flow of one inner channel against its gap, at the loss of its
    neighbours: straight guess, friction only, with inlet and outlet loss."""
    base = c.core()
    w = base["w"]
    nom = base["std"].channels[0]
    v0 = nom.velocity(base["dpc_std"], w["rho"], w["mu"])
    rows = []
    for k in range(0, 41):
        g = (1.73 + 0.025 * k) * 1e-3
        ch = m.Channel("h", c.WIDTH, g, c.L_CH, k_in=nom.k_in, k_out=nom.k_out)
        v = ch.velocity(base["dpc_std"], w["rho"], w["mu"])
        s = g / c.GAP
        fr = (m.slot_dh(c.WIDTH, g) / nom.dh) ** (5 / 7) * s
        rows.append([g * 1e3, v / v0 * s, fr, s, s ** 3, 1 / (v / v0 * s)])
    write_csv("diagrams/data/ch20-gapflow.csv",
              ["g", "net", "fric", "guess", "lam", "rise"], rows)
    s = 2.13 / 2.23
    dr = m.slot_dh(c.WIDTH, 2.13e-3) / nom.dh
    r.line("The puzzle by hand: gap 2.13 mm against 2.23 mm")
    r.kv("gap ratio", s, ".5f")
    r.kv("D_h ratio", dr, ".5f")
    r.kv("flow, gap ratio ^(12/7)", s ** (12 / 7), ".4f")
    r.kv("flow, D_h ratio ^(5/7) x gap ratio", dr ** (5 / 7) * s, ".4f")
    r.kv("laminar, gap ratio ^3", s ** 3, ".4f")
    hot = m.Channel("h", c.WIDTH, 2.13e-3, c.L_CH, k_in=nom.k_in, k_out=nom.k_out)
    r.kv("with inlet and outlet loss (program)",
         hot.velocity(base["dpc_std"], w["rho"], w["mu"]) / v0 * s, ".4f")
    return base


def average(r, base):
    """Why 3.06 and not 3.40 m/s: area and bypass, then wide channels."""
    w = base["w"]
    a551 = 551 * c.WIDTH * c.GAP
    a_std = sum(ch.area * ch.n for ch in base["std"].channels)
    a_ctl = sum(ch.area * ch.n for ch in base["ctl"].channels)
    a_all = c.N_STD * a_std + c.N_CTL * a_ctl
    q_el = base["q_tot"] - sum(base["flows"][2:])
    r.line()
    r.line("From the 551-channel estimate to the network")
    r.kv("area of 551 channels (m2)", a551, ".5f")
    r.kv("area of one standard, one control element (mm2)", f"{a_std*1e6:.1f}  {a_ctl*1e6:.1f}")
    r.kv("area of all channels of all elements (m2)", a_all, ".5f")
    r.kv("flow through the elements (m3/h)", q_el * 3600, ".2f")
    r.kv("mean velocity over that area (m/s)", q_el / a_all, ".3f")
    v_in = base["std"].channels[0].velocity(base["dpc_std"], w["rho"], w["mu"])
    r.kv("inner channel, network (m/s)", v_in, ".3f")
    slots = [ch for ch in base["ctl"].channels if ch.name == "slot"][0]
    q_slot = slots.flow(base["dpc_ctl"], w["rho"], w["mu"])
    r.kv("both absorber slots of one control element (m3/h)", q_slot * 3600, ".2f")
    r.kv("share of the control element flow", q_slot / base["q_ctl"], ".4f")


def heat(r, base):
    w = base["w"]
    r.line()
    r.line("Heat made by the pressure loss, against the heat of the fuel")
    dp = base["dp"]
    r.kv("core loss (Pa)", dp, ".0f")
    r.kv("warming by the loss dp/(rho cp) (K)", dp / (w["rho"] * w["cp"]), ".5f")
    r.kv("warming by 10 MW (K)", c.POWER / (c.W_NOM * w["cp"]), ".3f")
    r.kv("dissipated power Q dp (kW)", base["q_tot"] * dp / 1e3, ".2f")


def scatter(r, base):
    """Histogram of the rise factor (same sampling as WE 20-6) and the normal
    curve of the linear rule; the largest of 551 independent channels."""
    tol = c.ch20("tolerance")
    sd = tol["gap_sd_mm"] * c.MM
    w = base["w"]
    nom = base["std"].channels[0]
    v0 = nom.velocity(base["dpc_std"], w["rho"], w["mu"])
    grid = [c.GAP + (k - 44) * 0.01e-3 for k in range(89)]
    vg = [m.Channel("h", c.WIDTH, g, c.L_CH, k_in=nom.k_in, k_out=nom.k_out)
          .velocity(base["dpc_std"], w["rho"], w["mu"]) / v0 for g in grid]

    def rise(g):
        return 1.0 / (m.interp(g, grid, vg) * g / c.GAP)

    rng = random.Random(tol["seed"])
    n = int(tol["n_mc"])
    xs = [rise(rng.gauss(c.GAP, sd)) for _ in range(n)]
    mean = sum(xs) / n
    s_x = (sum((x - mean) ** 2 for x in xs) / (n - 1)) ** 0.5
    s_lin = 1.64 * sd / c.GAP
    lo, hi, nb = 0.86, 1.18, 32
    h = (hi - lo) / nb
    cnt = [0] * nb
    for x in xs:
        k = int((x - lo) / h)
        if 0 <= k < nb:
            cnt[k] += 1
    write_csv("diagrams/data/ch20-mchist.csv", ["x", "p"],
              [[lo + k * h, cnt[k] / n / h] for k in range(nb)] + [[hi, 0.0]])
    write_csv("diagrams/data/ch20-mclin.csv", ["x", "p"],
              [[lo + k * 0.004, math.exp(-0.5 * ((lo + k * 0.004 - 1) / s_lin) ** 2)
                / (s_lin * math.sqrt(2 * math.pi))] for k in range(81)])
    worst = sorted(max(rise(rng.gauss(c.GAP, sd)) for _ in range(551)) for _ in range(2000))
    xs.sort()
    r.line()
    r.line("Scatter of the rise factor, gap sd 0.05 mm")
    r.kv("samples", n, "d")
    r.kv("mean, sd", f"{mean:.4f}  {s_x:.4f}")
    r.kv("linear sd", s_lin, ".4f")
    for pr in (0.95, 0.999):
        d = (n * pr * (1 - pr)) ** 0.5      # standard error of the rank
        k0 = int(pr * n)
        se = (xs[min(n - 1, round(k0 + d))] - xs[round(k0 - d)]) / 2
        r.kv(f"quantile {pr}: sampled, its standard error, linear",
             f"{xs[k0]:.4f}  {se:.4f}  {1 + (1.6449 if pr == 0.95 else 3.0902) * s_lin:.4f}")
    r.kv("share of channels with gap below 2.13 mm", sum(1 for x in xs if x > rise(2.13e-3)) / n, ".4f")
    p = 0.5 * math.erfc(2 / math.sqrt(2))
    r.kv("normal law, beyond two sd", p, ".5f")
    r.kv("expected number among 551", 551 * p, ".1f")
    r.kv("largest of 551 independent channels: median, 95 %",
         f"{worst[1000]:.4f}  {worst[1900]:.4f}")
    r.kv("plus and minus 0.10 mm: rise", f"{rise(2.13e-3):.4f}  {rise(2.33e-3):.4f}")


if __name__ == "__main__":
    profiles()
    rows = temperature()
    r = Report()
    base = gap_flow(r)
    average(r, base)
    heat(r, base)
    scatter(r, base)
    r.line()
    r.line("Friction loss (kPa), same mass flow, water at 20, 38, 60 C")
    r.kv("  20, 38, 60 C", "  ".join(f"{x[1]:.2f}" for x in rows if x[0] in (20, 38, 60)))
    r.save(OUT + "l_figs.txt")
