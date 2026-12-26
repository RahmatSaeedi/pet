"""Lesson d-gmpe: the ground-motion model, its lognormal scatter, and the role of sigma.

Form (teaching coefficients, A-822):  ln Y = c0 + c1 (M-6) + c2 ln(R/10) + c3 (R-10),
R = sqrt(r^2 + h^2).  Y is the spectral acceleration in g; sigma is the standard
deviation of ln Y about the median.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report

G = c.GM["pga"]


# [start: gmpe]
def median(mag, r_epi, coef, h=8.0):
    """Median spectral acceleration [g].

    ln Y = c0 + c1 (M-6) + c2 ln(R/10) + c3 (R-10)."""
    r = math.hypot(r_epi, h)
    return math.exp(coef["c0"] + coef["c1"] * (mag - 6.0)
                    + coef["c2"] * math.log(r / 10.0)
                    + coef["c3"] * (r - 10.0))
# [end: gmpe]


def main():
    r = Report()
    r.line("median PGA [g] against magnitude and epicentral distance (h = 8 km)")
    rs = (5.0, 10.0, 20.0, 40.0, 80.0)
    rows = [[mm] + [median(mm, x, G) for x in rs] for mm in (5.0, 6.0, 6.5, 7.0, 7.5)]
    r.table(["M \\ r [km]"] + [f"{x:.0f}" for x in rs], rows, [".1f"] + [".4f"] * len(rs))
    r.line()
    mm, rr = 6.5, 15.0
    med = median(mm, rr, G)
    s = G["sigma"]
    r.line(f"scenario M = {mm}, r = {rr} km: median = {med:.4f} g, sigma = {s}")
    r.line(f"mean = median exp(sigma^2/2) = {med * math.exp(s * s / 2):.4f} g")
    r.line(f"84th percentile = median exp(sigma) = {med * math.exp(s):.4f} g")
    r.line(f"2.3 % exceedance (+2 sigma) = {med * math.exp(2 * s):.4f} g")
    r.line()
    rows = []
    for k in (-1.0, 0.0, 1.0, 2.0, 3.0):
        z = med * math.exp(k * s)
        rows.append([k, z, m.p_gt(z, math.log(med), s)])
    r.table(["eps", "z [g]", "P[Y > z]"], rows, [".1f", ".4f", ".5f"])
    r.line()
    r.line("the same scenario, three values of sigma: P[Y > z] at fixed z")
    rows = []
    for z in (0.1, med, 0.2, 0.5, 1.0):
        rows.append([z] + [m.p_gt(z, math.log(med), sg) for sg in (0.3, 0.6, 0.9)])
    r.table(["z [g]", "sigma 0.3", "sigma 0.6", "sigma 0.9"], rows, [".4f", ".5f", ".5f", ".5f"])
    r.line()
    r.line("spectral ordinates for M = 6.5, r = 15 km (median) and sigma by period")
    rows = [[c.PERIOD_OF[k], median(mm, rr, v), v["sigma"]] for k, v in c.GM.items()]
    r.table(["T [s]", "median SA [g]", "sigma"], rows, [".1f", ".4f", ".2f"])
    c.publish(gmpe_med_M65_r15=med, gmpe_p_med=m.p_gt(med, math.log(med), s),
              gmpe_p_2sigma=m.p_gt(med * math.exp(2 * s), math.log(med), s))
    xs = np.logspace(0.3, 2.0, 40)
    r.save(c.out("l_gmpe"))


if __name__ == "__main__":
    main()
