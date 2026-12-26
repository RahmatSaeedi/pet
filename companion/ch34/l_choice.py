"""Lessons j6-j8: (j6) three routes to one thickness, (j7) material at equal
B, mass and build-able rounding, (j8) sensitivity of thickness to its inputs.
Outputs: expected/l_routes.txt, l_material.txt, l_sensitivity.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
import l_suite as ls
from common import Report, m, write_csv
from homayoun.chapters import load


def b_slab(x_mm, mat="Pb"):
    xs, bs, _ = c.curve(mat)
    return float(np.exp(np.interp(x_mm / 10.0, xs, np.log(bs))))


def old_curve_x(bt, drop):
    """Lead (mm) for bt from the first program of the chapter: coherent
    scattering counted as absorption (drop=False), or left out (drop=True)."""
    xs = [1.6, 1.8, 2.0, 2.2, 2.4]
    r = [m.mc_absorb_coherent("Pb", x, n=N_OLD, seed=34, drop_coherent=drop) for x in xs]
    lb = np.log([a["B"] for a in r])
    k = int(np.argmin(abs(lb - math.log(bt))))
    return float(np.interp(math.log(bt), lb[::-1], xs[::-1])) * 10, r[k]["se"] / r[k]["B"]


N_OLD = 400000


def routes():
    d1 = ls.annual_unshielded_mSv(750)
    bt = c.P_B * 2.5 ** 2 / d1
    m33 = load(33, "model")
    mu_nc = float(m33.make_medium("lead").mu(m.E511))
    x_abs, se1 = old_curve_x(bt, False)
    x_drop, se2 = old_curve_x(bt, True)
    rows = [("narrow, mu total", m.narrow_x(bt, "Pb") * 10), ("narrow, mu without coherent", math.log(1 / bt) / mu_nc * 10),
            ("MC, coherent = absorption", x_abs), ("MC, coherent left out", x_drop),
            ("this chapter's curve (Ch 33 program)", c.mc_x(bt, "Pb") * 10),
            ("GATE fit, Oumano 2025", m.archer_x(bt, *c.gate("Pb")) * 10),
            ("TG-108 parameters", c.archer_x(bt, "Pb") * 10)]
    rep = Report()
    rep.line("j6: several answers for one lead wall")
    rep.kv("target B", bt, ".5f")
    rep.kv("mu total / without coherent (1/cm)", f"{m.mu_lin('Pb'):.4f} / {mu_nc:.4f}")
    rep.line("route                                   mm    B of our curve there / target")
    for n, x in rows:
        rep.line(f"{n:38s} {x:6.2f} {b_slab(x) / bt:10.2f}")
    rep.line(f"analog runs: n = {N_OLD}, seed 34, se of B near target {se1 * 100:.1f} %, {se2 * 100:.1f} %")
    rep.save("companion/ch34/expected/l_routes.txt")
    write_csv("diagrams/data/ch34-routes.csv", ["i", "x"], [[k + 1, x] for k, (_, x) in enumerate(rows)])
    return bt, rows[0][1], rows[4][1], rows[6][1]


def material(bt, xm):
    rep = Report()
    rep.line("j7: material at equal B, areal mass, build-able rounding")
    rep.line("narrow-beam thickness for B = target, 511 keV")
    rep.line("material  mu 1/cm  rho g/cm3  x mm   kg/m2   kPa")
    out = {}
    for mat in ("Pb", "W", "concrete"):
        mu, rho = m.mu_lin(mat), m.density(mat)
        x = math.log(1 / bt) / mu * 10
        mass = rho * x / 10 * 10.0            # g/cm2 -> kg/m2 : rho[g/cm3]*x[cm]*10
        out[mat] = (mu, rho, x, mass)
        rep.line(f"{mat:8s} {mu:8.4f} {rho:9.2f} {x:7.1f} {mass:7.1f} {mass * 9.80665 / 1000:6.2f}")
    rep.kv("W thickness / Pb thickness", out["W"][2] / out["Pb"][2], ".3f")
    rep.kv("W mass / Pb mass", out["W"][3] / out["Pb"][3], ".3f")
    rep.kv("mu/rho Pb (cm2/g)", out["Pb"][0] / out["Pb"][1], ".4f")
    rep.kv("mu/rho W (cm2/g)", out["W"][0] / out["W"][1], ".4f")
    rep.kv("mu/rho concrete (cm2/g)", out["concrete"][0] / out["concrete"][1], ".4f")
    rep.kv("concrete mass / Pb mass", out["concrete"][3] / out["Pb"][3], ".3f")
    rep.line()
    d1 = ls.annual_unshielded_mSv(750)
    rep.line("rounding the slab-MC lead thickness up to what can be built")
    rep.kv("computed", xm, ".2f")
    rep.line("choice            built mm  B_MC/target  annual mSv at point")
    for name, x in (("computed", xm), ("0.5 mm step", math.ceil(xm / 0.5) * 0.5),
                    ("1 mm step", math.ceil(xm)),
                    ("1.6 mm sheets", math.ceil(xm / 1.6) * 1.6),
                    ("3.2 mm sheets", math.ceil(xm / 3.2) * 3.2)):
        b = b_slab(x)
        ann = b * d1 / 2.5 ** 2
        rep.line(f"{name:16s} {x:8.2f} {b / bt:12.3f} {ann:14.4f}")
    xc = c.mc_x(bt, "concrete")
    rep.kv("concrete, MC curve (cm)", xc, ".2f")
    rep.kv("concrete mass / lead mass, both on the MC curve", xc * m.density("concrete") / (xm / 10 * m.density("Pb")), ".2f")
    rep.kv("lead mass, MC curve (kg/m2)", xm * m.density("Pb"), ".0f")
    rep.kv("concrete mass, MC curve (kg/m2)", xc * m.density("concrete") * 10, ".0f")
    rep.save("companion/ch34/expected/l_material.txt")


def sensitivity(bt, xn, xm):
    mu = m.mu_lin("Pb")
    d1 = ls.annual_unshielded_mSv(750)
    rep = Report()
    rep.line("j8: thickness against its inputs, wall of WE 34-1 (lead)")
    rep.kv("base: slab MC (mm) / narrow (mm)", f"{xm:.2f} / {xn:.2f}")
    rep.kv("ln2 / mu (mm)", math.log(2) / mu * 10, ".3f")
    rep.kv("ln10 / mu (mm)", math.log(10) / mu * 10, ".2f")
    rep.kv("ln2 / mu, concrete (cm)", math.log(2) / m.mu_lin("concrete"), ".2f")
    rep.line("input        B exponent   change   dx narrow   dx slab MC")
    for name, expo in (("T", -1), ("d", 2), ("workload", -1), ("P", 1)):
        for fac in (2.0, 0.5, 1.1):
            bn = bt * fac ** expo
            if bn >= 1.0:
                rep.line(f"{name:10s} {expo:+4d} {fac:10.1f}   B >= 1: no shield")
                continue
            dxn = math.log(fac ** expo) / (-mu) * 10
            xmn = c.mc_x(bn, "Pb") * 10
            rep.line(f"{name:10s} {expo:+4d} {fac:10.1f} {dxn:+11.2f} {xmn - xm:+12.2f}")
    rep.line()
    rep.line("slope dx/dln(input): narrow = |exponent|/mu exactly")
    for name, expo in (("T", 1), ("d", 2), ("workload", 1), ("P", 1)):
        rep.line(f"{name:10s} {expo / mu * 10:8.3f} mm per unit of ln")
    rep.line()
    rep.line("slab MC slope at the base point (centred difference, +-10 % in B)")
    xl = c.mc_x(bt * 1.1, "Pb") * 10
    xh = c.mc_x(bt / 1.1, "Pb") * 10
    rep.kv("dx/dln(1/B), slab MC (mm)", (xh - xl) / (2 * math.log(1.1)), ".3f")
    rep.kv("1/mu (mm)", 10 / mu, ".3f")
    rep.save("companion/ch34/expected/l_sensitivity.txt")


def main():
    bt, xn, xm, xa = routes()
    material(bt, xm)
    sensitivity(bt, xn, xm)


if __name__ == "__main__":
    main()
