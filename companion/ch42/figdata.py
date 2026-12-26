"""Plot data of the Chapter 42 figures that no lesson program writes (diagrams/data/ch42-*.csv)."""
from __future__ import annotations

import math

import numpy as np

import common as c
import l_geom
import l_mcda as lm
import model as m
from homayoun.report import write_csv
from we8 import table


def main():
    T = np.logspace(1, 5, 81)
    write_csv(c.csv("life"), ["T", "p60", "p1"], [[t, m.p_exceed(1 / t, 60.0), m.p_exceed(1 / t, 1.0)] for t in T])
    # maximum of n exponentials: densities for n = 1, 10, 100, 1000
    x = np.linspace(0, 14, 141)
    dens = lambda n, v: n * (1 - math.exp(-v)) ** (n - 1) * math.exp(-v)
    write_csv(c.csv("maxima"), ["x", "n1", "n10", "n100", "n1000"], [[v] + [dens(n, v) for n in (1, 10, 100, 1000)] for v in x])
    # probability paper: the thirty points and the two engineers' lines
    v = np.sort(c.flood_record())
    n = len(v)
    write_csv(c.csv("paper"), ["y", "x"], [[-math.log(-math.log((i + 1) / (n + 1))), float(v[i])] for i in range(n)])
    a1, b1 = m.gumbel_fit_pp(v, "weibull")
    a2, b2 = m.gumbel_fit_mle(v)
    write_csv(c.csv("lines"), ["y", "line", "ml"], [[y, a1 + b1 * y, a2 + b2 * y] for y in (-1.5, m.y_of_T(1e4), 10.0)])
    # the shape: level against T for three shapes on the profile
    pub = []
    for y in np.linspace(0.4, 9.3, 60):
        t = 1 / (1 - math.exp(-math.exp(-y)))
        row = [y]
        for xi in (0.0, 0.1, 0.2):
            q = m.gev_profile(v, [xi], (a2, b2))[0]
            row.append(m.gev_return_level(q[1], q[2], xi, t))
        pub.append(row)
    write_csv(c.csv("shape"), ["y", "x0", "x1", "x2"], pub)
    # source geometry
    rho = np.linspace(0, 65, 131)
    write_csv(c.csv("geom"), ["r", "line", "disk"], [[t, l_geom.cdf_line(t), min(1.0, (t / c.AREA["radius"]) ** 2)] for t in rho])
    # risk: contribution of each interval of acceleration
    rows, tot = table(c.LIFE["fragility_am_g"], c.LIFE["fragility_beta"])
    write_csv(c.csv("risk"), ["a", "dlam", "prod"], [[i, 1e6 * q[2], 1e6 * q[-1]] for i, q in enumerate(rows)])
    # the two cells against the weight of the first criterion
    K = c.MC
    F, X, Y = lm.layers()
    ok = (F[:, 0] <= K["excl_pga_g"]) & (F[:, 1] >= K["excl_flood_m"])
    w0 = np.array([K["w_seis"], K["w_flood"], K["w_pop"], K["w_water"], K["w_access"]])
    s0 = lm.score(F[ok], w0)
    i, j = np.argsort(-s0)[:2]
    out = []
    for w in np.linspace(0.1, 0.6, 26):
        ww = w0 * (1 - w) / (1 - w0[0])
        ww[0] = w
        s = lm.score(F[ok], ww)
        out.append([w, s[i], s[j]])
    write_csv(c.csv("mcda"), ["w", "a", "b"], out)
    d = np.array([q[1] - q[2] for q in out])
    ws = np.array([q[0] for q in out])
    cross = float(np.interp(0.0, -d, ws))
    c.publish(mcda_w_cross=cross)
    print("weight of the first criterion at which the first two cells tie:", round(cross, 4))


if __name__ == "__main__":
    main()
