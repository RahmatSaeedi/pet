"""Lesson g-cylinder: J0 built from its power series (partial sums), its
first zero by bisection, J1 = -J0', the integral of x J0, and the buckling
of an HRR-size bare cylinder (benchmark equal-area radius, active height).
Writes the curves for fig-ch07-g-bessel."""
from __future__ import annotations

import math

from scipy.special import j0, j1, y0

from common import data, model
from homayoun.report import Report, write_csv
import lib_g


# [start: solve]
def solve():
    sums = [(n, lib_g.j0_series(2.0, n), lib_g.j0_series(2.4048, n))
            for n in (1, 2, 3, 4, 5, 6, 8, 12)]
    zero, steps = lib_g.bisect(lambda x: lib_g.j0_series(x), 2.0, 3.0)
    j1z = lib_g.j1_series(zero)
    integ = lib_g.int_x_j0(zero)
    r = data.reg("hrr.fuel_trap_radius_cm")
    h = data.reg("hrr.active_height") / 10.0  # mm -> cm
    br2 = (zero / r) ** 2
    bz2 = (math.pi / h) ** 2
    return dict(sums=sums, zero=zero, steps=steps, j1z=j1z, integ=integ,
                r=r, h=h, br2=br2, bz2=bz2)
# [end: solve]


def main():
    s = solve()
    rep = Report()
    rep.line("Partial sums of the J0 series")
    rep.table(["terms", "J0(2.0)", "J0(2.4048)"],
              [[n, a, b] for n, a, b in s["sums"]], ["d", ".7f", ".7f"])
    rep.kv("scipy J0(2.0) for comparison", float(j0(2.0)), ".7f")
    rep.line()
    rep.line("First bisection steps on [2, 3]")
    a, b, hist = 2.0, 3.0, []
    for _ in range(6):
        m = 0.5 * (a + b)
        fm = lib_g.j0_series(m)
        hist.append([a, b, m, fm])
        if lib_g.j0_series(a) * fm <= 0:
            b = m
        else:
            a = m
    rep.table(["a", "b", "mid", "J0(mid)"], hist,
              [".5f", ".5f", ".5f", "+.5f"])
    rep.kv("first zero of J0 (bisection)", s["zero"], ".6f")
    rep.kv("bisection steps from [2, 3]", s["steps"], "d")
    rep.kv("model constant J0_ZERO", model.J0_ZERO, ".6f")
    rep.kv("J1 at the zero (series)", s["j1z"], ".6f")
    rep.kv("integral of x J0 from 0 to zero", s["integ"], ".6f")
    rep.kv("zero x J1(zero)", s["zero"] * s["j1z"], ".6f")
    rep.line()
    rep.line("HRR-size bare cylinder (no extrapolation distance)")
    rep.kv("equal-area radius R", s["r"], ".2f", "cm")
    rep.kv("active height H", s["h"], ".1f", "cm")
    rep.kv("radial (2.405/R)^2", s["br2"], ".4e", "1/cm2")
    rep.kv("axial (pi/H)^2", s["bz2"], ".4e", "1/cm2")
    rep.kv("B^2 total", s["br2"] + s["bz2"], ".4e", "1/cm2")
    rep.kv("radial share of B^2", s["br2"] / (s["br2"] + s["bz2"]), ".3f")
    rep.save("companion/ch07/expected/lesson_g_bessel.txt")
    rows = []
    for i in range(1, 401):
        x = i * 0.025
        rows.append([x, float(j0(x)), float(j1(x)), max(float(y0(x)), -1.5)])
    write_csv("diagrams/data/ch07-g-bessel.csv", ["x", "j0", "j1", "y0"], rows)


if __name__ == "__main__":
    main()
