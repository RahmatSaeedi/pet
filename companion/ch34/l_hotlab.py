"""Lesson j4: hot lab in method form: hot-cell wall, vial pot and L-block.
Output: expected/l_hotlab.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m


def main():
    hc = c.r("hot_cell")
    rep = Report()
    rep.line("Lesson j4: hot lab in method form")
    a, d, h, t = hc["activity_MBq"], hc["d_m"], hc["hours_per_year"], hc["occupancy"]
    d1 = c.GAMMA * a * h / 1000.0 / 1000.0            # Gy/a at 1 m (kerma ~ dose)
    xs, bs, ses = c.curve("Pb")
    k = int(np.argmin(abs(xs - 2.0)))
    rep.line(f"slab-MC curve: n = {c.r('mc_settings')['histories']} per depth; "
             f"se of B at {xs[k]:.1f} cm Pb = {ses[k] / bs[k] * 100:.2f} %")
    rep.line("A. Hot-cell wall for a standing F-18 loading")
    rep.kv("activity in the cell (MBq)", a, ".0f")
    rep.kv("operator distance (m) / hours per year", f"{d} / {h:.0f}")
    rep.kv("unshielded annual dose at 1 m (mSv/a)", d1 * 1000, ".3e")
    rep.line("goal    B           Pb mm: narrow  slab MC  TG-108")
    for p in (c.P_A, c.P_B):
        b = p * d ** 2 / (t * d1 * 1000.0)
        xn = m.narrow_x(b, "Pb") * 10
        try:
            xm = f"{c.mc_x(b, 'Pb') * 10:8.1f}"
        except ValueError:
            xm = " >50 (off)"
        try:
            xa = f"{c.archer_x(b, 'Pb') * 10:8.1f}"
        except ValueError:
            xa = " >50 (off)"
        rep.line(f"{p:5.1f} {b:10.3e} {xn:14.1f} {xm:>10s} {xa:>10s}")
    rep.line()
    rep.line("B. Vial pot: dose rate at 0.3 m from a 5 GBq vial (uGy/h)")
    av, dv = 5000.0, 0.3
    free = c.GAMMA * av / dv ** 2
    rep.kv("unshielded, no body (uGy/h)", free, ".3e")
    rep.line("Pb mm   B (slab MC)   uGy/h")
    for x in (0, 10, 20, 30, 40, 50):
        if x == 0:
            bx = 1.0
        else:
            xs, bs, _ = c.curve("Pb")
            bx = float(np.exp(np.interp(x / 10.0, xs, np.log(bs))))
        rep.line(f"{x:5d} {bx:14.3e} {free * bx:12.3e}")
    rep.line("(curve of the slab: a small pot is a point source: see lesson)")
    rep.line()
    rep.line("Distance versus shield: 5 GBq vial, uGy/h")
    rep.line("r m    no shield   30 mm Pb   50 mm Pb")
    xs, bs, _ = c.curve("Pb")
    b30 = float(np.exp(np.interp(3.0, xs, np.log(bs))))
    b50 = float(np.exp(np.interp(5.0, xs, np.log(bs))))
    for r_ in (0.15, 0.3, 0.6, 1.0):
        f0 = c.GAMMA * av / r_ ** 2
        rep.line(f"{r_:4.2f} {f0:12.1f} {f0 * b30:10.2f} {f0 * b50:10.3f}")
    rep.line()
    rep.line("C. Why a pot is not a slab: 50 mm Pb, point source at 0.3 m")
    mu = m.mu_lin("Pb")
    rep.kv("narrow-beam exp(-mu x), x = 5 cm", math.exp(-mu * 5.0), ".3e")
    xs, bs, _ = c.curve("Pb")
    rep.kv("slab MC B at 5 cm", float(np.exp(np.interp(5.0, xs, np.log(bs)))), ".3e")
    rep.kv("ratio slab / narrow", float(np.exp(np.interp(5.0, xs, np.log(bs)))) / math.exp(-mu * 5.0), ".2f")
    rep.save("companion/ch34/expected/l_hotlab.txt")


if __name__ == "__main__":
    main()
