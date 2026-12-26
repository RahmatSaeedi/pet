"""Lesson d-curve: the hazard curve, return-period levels and their sensitivities.

PGA hazard of the two teaching sources (fault A-821 line, area A-832 disk) with the
teaching ground-motion model (A-822). n = 32 quadrature nodes in each variable; the
convergence estimate of lesson d-hazint (relative error below 1e-8 at these z) is why
no node-count column appears here.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report

GM = c.GM["pga"]
NN = 32
TR = [c.LIFE["tr_a"], c.LIFE["tr_b"], c.LIFE["tr_c"]]


def curve(sources, coef=GM, **kw):
    return np.array([m.hazard(sources, z, coef, NN, NN, **kw) for z in c.Z_GRID])


def levels(lams):
    return [m.level_at_rate(c.Z_GRID, lams, 1.0 / T) for T in TR]


def main():
    r = Report()
    lam = curve(c.SOURCES)
    lam_f = curve([c.FAULT])
    lam_a = curve([c.AREA])
    r.line("annual exceedance rate of PGA z (two sources, sigma = %.2f)" % GM["sigma"])
    rows = []
    for z in (0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5):
        a = m.hazard([c.FAULT], z, GM, NN, NN)
        b = m.hazard([c.AREA], z, GM, NN, NN)
        rows.append([z, a, b, a + b, 1.0 / (a + b)])
    r.table(["z [g]", "fault", "area", "total", "T=1/total [a]"], rows,
            [".2f", ".3e", ".3e", ".3e", ".0f"])
    r.line()
    lv = levels(lam)
    r.line("PGA with annual exceedance rate 1/T (interpolated in ln-ln)")
    r.table(["T [a]", "annual rate", "PGA [g]", "P over life"],
            [[T, 1 / T, z, m.p_exceed(1 / T, c.LIFE["life_y"])] for T, z in zip(TR, lv)],
            [".0f", ".3e", ".4f", ".5f"])
    # local log-log slope
    ks = []
    for z in lv:
        e = 1e-3
        k = -(math.log(m.hazard(c.SOURCES, z * (1 + e), GM, NN, NN)) - math.log(m.hazard(c.SOURCES, z * (1 - e), GM, NN, NN))) / (math.log(1 + e) - math.log(1 - e))
        ks.append(k)
    r.line("local log-log slope k at 475, 2475, 10000 a: " + ", ".join(f"{k:.2f}" for k in ks))
    r.line("a factor 10 in return period multiplies the PGA by 10^(1/k):")
    r.line("  " + ", ".join(f"x{10 ** (1 / k):.2f}" for k in ks))
    r.line()
    a_share = [m.hazard([c.AREA], z, GM, NN, NN) / m.hazard(c.SOURCES, z, GM, NN, NN) for z in lv]
    r.line("share of the area source in lambda there: " + ", ".join(f"{s:.3f}" for s in a_share))
    r.line()
    r.line("sensitivity of the PGA with return period T (change against the base)")
    rows = []
    base = lv
    def add(name, lvv):
        rows.append([name] + [x for x in lvv] + [lvv[2] / base[2] - 1])
    add("base", base)
    for sc in (0.7, 1.3):
        add(f"sigma x {sc}", levels(curve(c.SOURCES, sigma_scale=sc)))
    add("eps truncated at 3", levels(curve(c.SOURCES, eps_max=3.0)))
    add("eps truncated at 2", levels(curve(c.SOURCES, eps_max=2.0)))
    for mu in (7.0, 7.6):
        f2 = dict(c.FAULT)
        f2["mu"] = mu
        add(f"fault Mmax {mu}", levels(curve([f2, c.AREA])))
    for db in (-0.1, 0.1):
        f2 = dict(c.FAULT)
        f2["b"] = f2["b"] + db
        a2 = dict(c.AREA)
        a2["b"] = a2["b"] + db
        add(f"b {db:+.1f}", levels(curve([f2, a2])))
    for sc in (0.7, 1.3):
        f2, a2 = dict(c.FAULT), dict(c.AREA)
        f2["nu"] *= sc
        a2["nu"] *= sc
        add(f"rates x {sc}", levels(curve([f2, a2])))
    r.table(["case", "475 a", "2475 a", "10000 a", "chg at 1e4"], rows, ["s", ".4f", ".4f", ".4f", "+.3f"])
    pubd = levels(np.array([m.hazard_abs14(c.SOURCES, z, NN, NN) for z in c.Z_GRID]))
    r.line("the same sources with the published ground-motion model (A-834, sigma 0.7146):")
    r.line("  " + ", ".join(f"{z:.4f} g" for z in pubd) + f"; change at 1e4 a {pubd[2] / lv[2] - 1:+.3f}")
    both = {}
    for nm, fn in (("published median, teaching sigma", lambda z: m.hazard_abs14(c.SOURCES, z, NN, NN, sigma=GM["sigma"])),
                   ("teaching median, published sigma", lambda z: m.hazard(c.SOURCES, z, GM, NN, NN, sigma_scale=m.ABS14["sigma"] / GM["sigma"]))):
        v = levels(np.array([fn(z) for z in c.Z_GRID]))
        both[nm] = v[2] / lv[2] - 1
        r.line(f"  {nm}: {v[2]:.4f} g at 1e4 a, change {both[nm]:+.3f}")
    r.line("  one row of the hand table by hand: P[a > 0.6 g | M 6.5, 15 km] = "
           + ", ".join(f"{m.p_gt(0.6, float(m.gmpe_mu_ln(6.5, 15.0, GM)), s):.4f} (sigma {s})" for s in (0.60, 0.78)))
    c.publish(curve_split=[float(v) for v in both.values()], curve_abs14=pubd, curve_pga_475=lv[0], curve_pga_2475=lv[1], curve_pga_10000=lv[2],
              curve_k_475=ks[0], curve_k_2475=ks[1], curve_k_10000=ks[2],
              curve_sig07=rows[1][4], curve_sig13=rows[2][4], curve_eps3=rows[3][4],
              curve_eps2=rows[4][4])
    write_csv(c.csv("hazard"), ["z", "total", "fault", "area", "pub"],
              [[z, a + b, a, b, m.hazard_abs14(c.SOURCES, z, NN, NN)] for z, a, b in zip(c.Z_GRID, lam_f, lam_a)])
    r.save(c.out("l_curve"))


if __name__ == "__main__":
    main()
