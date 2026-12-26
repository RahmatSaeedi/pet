"""Chapter 9 lesson i: the two terms of d ln k_inf / d r_W (eq-ch09-dlnk-dx) for
the HRR LEU cell, r_W = water-to-meat volume ratio, at three half water
channels: near the k_inf optimum, at the benchmark, and wider. Central
differences on the half water channel; p by equivalence with the fitted
Bell factor (as in WE 9-4)."""
from __future__ import annotations

import math

from common import bell_fit, cell_widths, extra_vf, four_factor, meat_anl, thermal_regions
from homayoun.report import Report

POINTS = [0.06, 0.1115, 0.2]


def ratio(w):
    vw, _ = extra_vf()
    return (w[2] + vw * w[3]) / w[0]


# [start: solve]
def solve(h=0.002):
    meat, a = meat_anl("leu"), bell_fit()
    rows = []
    for ww in POINTS:
        out = []
        for s in (-1, 1):
            w = cell_widths()
            w[2] = ww + s * h
            d = four_factor("leu", meat, widths=w, bell=a)
            out.append((ratio(w), d["f"], d["p"], d["k"]))
        (x0, f0, p0, k0), (x1, f1, p1, k1) = out
        dx = x1 - x0
        dlf = math.log(f1 / f0) / dx
        dlp = math.log(p1 / p0) / dx
        rows.append((ww, (x0 + x1) / 2, dlp, dlf, dlp + dlf,
                     math.log(k1 / k0) / dx))
    return rows
# [end: solve]


# [start: rule]
def rule(fuel="leu", water=None, a=None):
    """The hand rule of the lesson: -ln p against the share of the water in the
    thermal absorption (channel water and the water of the extra region)."""
    w = cell_widths()
    w[2] = water or w[2]
    meat = meat_anl(fuel)
    d = four_factor(fuel, meat, widths=w, bell=a or bell_fit())
    t = thermal_regions(meat, fuel, widths=w)
    phi, vw = d["cp"]["avg"], extra_vf()[0]
    total = sum(t["sa"][i] * phi[i] * w[i] for i in range(4))
    share = t["sa"][2] * (phi[2] * w[2] + vw * phi[3] * w[3]) / total
    lp, x = -math.log(d["p"]), ratio(w)
    return x, lp, share, (lp - share) / x, d["k"]
# [end: rule]


def main():
    rows = solve()
    r = Report()
    r.line("Terms of d ln k_inf / d r_W, r_W = water-to-meat volume ratio")
    r.table(["w cm", "r_W", "dlnp/drW", "dlnf/drW", "sum", "dlnk/drW"],
            [list(x) for x in rows],
            [".4f", ".3f", "+.5f", "+.5f", "+.5f", "+.5f"])
    r.line()
    r.line("The rule of the lesson: (-ln p - water share of absorption) / r_W,")
    r.line("with a constant resonance integral, and the slope of the full calculation")
    out = []
    for lab, fu, ww in (("LEU 20%", "leu", POINTS[0]), ("LEU 20%, benchmark", "leu", None),
                        ("LEU 20%", "leu", POINTS[2]), ("HEU 93%, benchmark", "heu", None)):
        x, lp, share, slope, _ = rule(fu, ww)
        h, w0 = 0.002, ww or cell_widths()[2]
        lo, hi = rule(fu, w0 - h), rule(fu, w0 + h)
        out.append([lab, x, lp, share, slope, math.log(hi[4] / lo[4]) / (hi[0] - lo[0])])
    r.table(["cell", "r_W", "-ln p", "water", "rule", "full"], out,
            ["s", ".2f", ".4f", ".4f", "+.4f", "+.4f"])
    r.save("companion/ch09/expected/moderation_slope.txt")


if __name__ == "__main__":
    main()
