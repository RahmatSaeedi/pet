"""Lessons d-chain and d-harvest: the in-pile parent -> daughter route
Yb-176 -> Yb-177 -> Lu-177 with burn-out, its closed form, and the growth of
the daughter AFTER the end of irradiation. Outputs: expected/l_d_chain.txt,
expected/l_d_harvest.txt, diagrams/data/ch25-indirect.csv
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

import common as c
from common import Report, m, data
from homayoun.report import write_csv


# [start: solve]
def rates():
    sc = c.yb_scenario()
    a1 = sc["r176"]                         # target removal (capture)
    a2 = sc["lam_yb177"]                    # Yb-177: decay only
    a3 = sc["lam177"] + sc["burn"]          # Lu-177: decay + burn-out
    return sc, a1, a2, a3


def n3_closed(t, sc, a1, a2, a3):
    """Lu-177 atoms per initial Yb-176 atom: three-member formula; feeding
    2 -> 3 is the DECAY of Yb-177 only (f23 = lambda of Yb-177)."""
    return m.three_member(1.0, sc["r176"], a1, a2, a3, sc["lam_yb177"], t)


def after_eob(n2, n3, t, sc):
    """Yb-177 and Lu-177 atoms t seconds after EOB (flux off, no burn-out)."""
    l2, l3 = sc["lam_yb177"], sc["lam177"]
    n2t = n2 * math.exp(-l2 * t)
    n3t = (n3 * math.exp(-l3 * t)
           + n2 * l2 / (l3 - l2) * (math.exp(-l2 * t) - math.exp(-l3 * t)))
    return n2t, n3t
# [end: solve]


def main():
    sc, a1, a2, a3 = rates()
    net = c.yb_network(sc)
    r = Report()
    r.line("Yb-176 -> Yb-177 -> Lu-177 in the trap, per initial Yb-176 atom")
    r.kv("capture rate of Yb-176 (a1 = p12)", a1, ".4e", "1/s")
    r.kv("Yb-177 decay constant (a2)", a2, ".4e", "1/s")
    r.kv("Lu-177 decay + burn-out (a3)", a3, ".4e", "1/s")
    r.kv("burn-out / lambda of Lu-177", sc["burn"] / sc["lam177"], ".4f")
    r.line()
    rows, err = [], 0.0
    for d in (0.25, 1, 2, 3, 5, 7, 10, 14, 21):
        t = d * c.DAY
        an = float(n3_closed(t, sc, a1, a2, a3))
        nu = net.advance([1, 0, 0, 0, 0, 0], t, True)[2]
        err = max(err, abs(an - nu) / an)
        free = float(n3_closed(t, sc, a1, a2, sc["lam177"]))
        rows.append([d, an, nu, free, an / free])
    r.table(["t d", "closed", "matrix", "no burn-out", "ratio"], rows,
            [".2f", ".4e", ".4e", ".4e", ".4f"])
    r.kv("max relative difference", err, ".1e")
    r.kv("level p12/a3 (constant target)", a1 / a3, ".4e")
    r.line()
    r.save("companion/ch25/expected/l_d_chain.txt")

    l2, l3 = a2, sc["lam177"]
    # harvest after a 7 d irradiation (burn-out on during irradiation)
    n_eob = net.advance([1, 0, 0, 0, 0, 0], sc["t_irr"], True)
    n2e, n3e = n_eob[1], n_eob[2]
    h = Report()
    h.line("After a 7 d irradiation: Lu-177 grows as Yb-177 decays")
    h.kv("Yb-177 atoms / Lu-177 atoms at EOB", n2e / n3e, ".4f")
    h.kv("Yb-177 activity / Lu-177 activity at EOB",
         n2e * l2 / (n3e * l3), ".1f")
    rows = []
    for hh in (0, 2, 4, 6, 8, 12, 24, 48):
        a, b = after_eob(n2e, n3e, hh * c.HOUR, sc)
        rows.append([hh, b / n3e, a * l2 / (n3e * l3)])
    h.table(["t h", "A_Lu(t)/A_Lu(0)", "A_Yb177/A_Lu(0)"],
            rows, [".0f", ".4f", ".3e"])
    # time of the maximum: lam2 N2 = lam3 N3
    g = lambda t: (l2 * after_eob(n2e, n3e, t, sc)[0]
                   - l3 * after_eob(n2e, n3e, t, sc)[1])
    t_best = brentq(g, 0.0, 48 * c.HOUR) if g(0.0) > 0 else 0.0
    h.kv("maximum of Lu-177 at t", t_best / c.HOUR, ".2f", "h after EOB")
    h.kv("gain at the maximum", after_eob(n2e, n3e, t_best, sc)[1] / n3e, ".4f")
    h.save("companion/ch25/expected/l_d_harvest.txt")
    h = Report()
    h.line("Gain at the maximum for other irradiation lengths (burn-out on)")
    rows = []
    for d in (0.5, 1, 2, 3, 7, 14):
        ne = net.advance([1, 0, 0, 0, 0, 0], d * c.DAY, True)
        f = lambda t: (l2 * after_eob(ne[1], ne[2], t, sc)[0]
                       - l3 * after_eob(ne[1], ne[2], t, sc)[1])
        tb = brentq(f, 0.0, 200 * c.HOUR) if f(0.0) > 0 else 0.0
        rows.append([d, ne[1] / ne[2], tb / c.HOUR,
                     after_eob(ne[1], ne[2], tb, sc)[1] / ne[2]])
    h.table(["T d", "N_Yb177/N_Lu", "t_best h", "gain"], rows,
            [".1f", ".4f", ".2f", ".4f"])
    h.line()
    h.line("1 d irradiation with burn-out switched off (the Chapter 4 model)")
    ne = c.yb_network(dict(sc, burn=0.0)).advance([1, 0, 0, 0, 0, 0], c.DAY, True)
    f0 = lambda t: (l2 * after_eob(ne[1], ne[2], t, sc)[0]
                    - l3 * after_eob(ne[1], ne[2], t, sc)[1])
    tb0 = brentq(f0, 0.0, 200 * c.HOUR)
    h.kv("t_best", tb0 / c.HOUR, ".2f", "h")
    h.kv("gain", after_eob(ne[1], ne[2], tb0, sc)[1] / ne[2], ".4f")
    h.save("companion/ch25/expected/l_d_harvest2.txt")
    tt = np.linspace(0, 21, 85)
    write_csv("diagrams/data/ch25-indirect.csv", ["t_d", "yb177", "lu177"],
              [[t, net.advance([1, 0, 0, 0, 0, 0], t * c.DAY, True)[1],
                net.advance([1, 0, 0, 0, 0, 0], t * c.DAY, True)[2]]
               for t in tt], ".6g")


if __name__ == "__main__":
    main()
