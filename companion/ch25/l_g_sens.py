"""Lesson g-sens: elasticities of the Lu-177 activity and Monte Carlo spread of
the inputs (A-488). Output: expected/l_g_sens.txt
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m, data


# [start: solve]
def a_eob(T_s, phi=1.0, sig=1.0, g=1.0, f=1.0, burn=1.0):
    """Lu-177 activity per initial Lu-176 atom (two-step model); every factor
    multiplies the nominal input. phi scales the whole flux; sig scales the
    thermal cross section of Lu-176; g its Westcott factor; f the ratio
    phi_th/phi_epi; burn the Lu-177 burn-out cross section."""
    sc = c.lu_direct()
    pos = sc["p"]
    th = sc["g"] * g * 2020.0 * sig * pos["phi_th"] * phi
    ep = 1087.0 * pos["phi_th"] * phi / (pos["f"] * f)
    r = (th + ep) * c.BARN
    p = r * (1 - sc["bm"])
    a = sc["lam177"] + sc["burn"] * burn * phi
    return sc["lam177"] * np.asarray(m.two_step(1.0, p, r, a, T_s))


def elasticity(name, T_s, h=1e-4):
    up, dn = {name: 1 + h}, {name: 1 - h}
    return ((math.log(a_eob(T_s, **up)) - math.log(a_eob(T_s, **dn)))
            / (math.log(1 + h) - math.log(1 - h)))
# [end: solve]


def main():
    u = data.reg("ch25.uncertainty")
    r = Report()
    T = 7 * c.DAY
    base = float(a_eob(T))
    r.line("Elasticity E = dln A / dln x of the 7 d EOB activity (Lu direct)")
    rows = []
    for name, label in (("phi", "phi_th (all fluxes)"), ("sig", "sigma0 Lu-176"),
                        ("g", "Westcott g"), ("f", "f = phi_th/phi_epi"),
                        ("burn", "sigma Lu-177")):
        rows.append([label, elasticity(name, T), elasticity(name, 3 * c.DAY),
                     elasticity(name, 14 * c.DAY)])
    r.table(["input", "E at 7 d", "E at 3 d", "E at 14 d"], rows,
            ["s", ".4f", ".4f", ".4f"])
    r.line("E = 1 means a 1 % change of the input changes A by 1 %")
    from l_c_coupled import lu_pair as _pair
    _, _, b0, a0 = _pair()
    r.kv("E of the flux at t*", elasticity("phi", m.t_max(b0, a0)), ".3f")
    r.kv("E of sigma0 at t*", elasticity("sig", m.t_max(b0, a0)), ".3f")
    from scipy.optimize import brentq
    r.kv("day on which E of the flux is zero",
         brentq(lambda d: elasticity("phi", d * c.DAY), 10.0, 60.0), ".1f", "d")
    r.kv("flux 5 % lower, 7 d: activity changes by",
         100 * (float(a_eob(T, phi=0.95)) / base - 1), "+.1f", "%")
    r.line()
    # t* sensitivity: scale phi and see t*
    sc, p, b, a = __import__("l_c_coupled").lu_pair()
    r.kv("t* at nominal flux", m.t_max(b, a) / c.DAY, ".3f", "d")
    t2 = m.t_max(b * 1.1, sc["lam177"] + sc["burn"] * 1.1)
    r.kv("t* with phi_th +10 %", t2 / c.DAY, ".3f", "d")
    r.line()
    rng = np.random.default_rng(int(u["seed"]))
    n = int(u["samples"])
    phi = rng.lognormal(0.0, float(u["phi_rel"]), n)
    sig = rng.lognormal(0.0, float(u["sigma_rel"]), n)
    gg = rng.lognormal(0.0, float(u["g_rel"]), n)
    ff = rng.lognormal(0.0, float(u["f_rel"]), n)
    fac = float(u["sigma_lu177_factor"])
    burn = np.exp(rng.uniform(-math.log(fac), math.log(fac), n))
    out = a_eob(T, phi, sig, gg, ff, burn) / base
    r.line(f"Monte Carlo, {n} samples, seed {u['seed']}, A(7 d) / A nominal")
    r.kv("mean", out.mean(), ".4f")
    r.kv("standard deviation", out.std(), ".4f")
    r.kv("relative sd", out.std() / out.mean(), ".4f")
    for q in (5, 50, 95):
        r.kv(f"percentile {q}", np.percentile(out, q), ".4f")
    r.line()
    # one input at a time
    r.line("Relative sd of A(7 d) with ONE input varied")
    rows = []
    for name, arr in (("phi", phi), ("sig", sig), ("g", gg), ("f", ff),
                      ("burn", burn)):
        o = a_eob(T, **{name: arr}) / base
        rows.append([name, o.std() / o.mean()])
    r.table(["input", "rel sd"], rows, ["s", ".4f"])
    quad = math.sqrt(sum(x[1] ** 2 for x in rows))
    r.kv("quadrature sum of the five", quad, ".4f")
    r.save("companion/ch25/expected/l_g_sens.txt")


if __name__ == "__main__":
    main()
