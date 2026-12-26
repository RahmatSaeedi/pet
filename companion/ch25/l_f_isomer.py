"""Lesson f-isomer: the Lu-177m / Lu-177 activity ratio of the direct route as
a function of irradiation time, position, waiting time and the unsettled
burn-out cross section; the same ratio for the indirect route (upper bound).
Output: expected/l_f_isomer.txt, diagrams/data/ch25-isomer.csv
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m, data
from homayoun.report import write_csv


# [start: solve]
def isomer_ratio(t_irr_d, wait_d=0.0, position="trap", sigma177=None):
    """A(Lu-177m)/A(Lu-177), t_irr_d of irradiation then wait_d of decay."""
    sc = c.lu_direct(position, sigma177)
    a = c.lu_atoms(sc)
    net = c.lu_network(sc)
    n = net.advance([a["n175"], a["n176"], 0, 0], t_irr_d * c.DAY, True)
    n = net.advance(n, wait_d * c.DAY, False)
    return n[3] * sc["lam177m"] / (n[2] * sc["lam177"])
# [end: solve]


def indirect_upper_bound():
    """Upper bound of the same ratio for the Yb route: Lu-177m needs Lu-176,
    which only comes from Lu-175 (the carrier) by capture."""
    sc = c.yb_scenario()
    a = c.yb_atoms(sc)
    net = c.yb_network(sc)
    n = net.advance([a["n176"], 0, 0, a["n174"], 0, 0], sc["t_irr"], True)
    n = net.advance(n, 3 * c.DAY, False)
    lu = c.lu_direct()
    # Lu-175 atoms are formed ~ linearly in time; bound with the final value
    n176 = lu["r175"] * n[5] * sc["t_irr"]
    n177m = lu["r176"] * lu["bm"] * n176 * sc["t_irr"]
    return n177m * lu["lam177m"] / (n[2] * sc["lam177"])


def indirect_full():
    """The same ratio at EOB with the whole chain followed: Yb-174 -> Yb-175 ->
    Lu-175 -> Lu-176 (ground-state branch) -> Lu-177m."""
    sc = c.yb_scenario()
    a = c.yb_atoms(sc)
    lu = c.lu_direct()
    gnd = 1.0 - m.act("lu175_isomer_population")
    names = ["Yb-176", "Yb-177", "Lu-177", "Yb-174", "Yb-175", "Lu-175",
             "Lu-176", "Lu-177m"]
    net = m.Network(
        names, [0.0, sc["lam_yb177"], sc["lam177"], 0.0, sc["lam_yb175"], 0.0,
                0.0, lu["lam177m"]],
        [sc["r176"], 0.0, sc["burn"], sc["r174"], 0.0, lu["r175"], lu["r176"], 0.0],
        {(0, 1): sc["r176"], (3, 4): sc["r174"], (5, 6): lu["r175"] * gnd,
         (6, 7): lu["r176"] * lu["bm"]},
        {(1, 2): sc["lam_yb177"], (4, 5): sc["lam_yb175"]})
    n = net.advance([a["n176"], 0, 0, a["n174"], 0, 0, 0, 0], sc["t_irr"], True)
    return n[7] * lu["lam177m"] / (n[2] * sc["lam177"])


def main():
    r = Report()
    r.line("A(177mLu)/A(177Lu) at EOB, direct route, enriched target")
    rows = []
    for d in (1, 3, 7, 14, 28):
        rows.append([d, isomer_ratio(d), isomer_ratio(d, position="core")])
    r.table(["T_irr d", "trap", "core"], rows, [".0f", ".4e", ".4e"])
    r.line()
    r.line("Growth of the ratio while the product waits (7 d in the trap)")
    rows = []
    for w in (0, 1, 3, 7, 14, 30):
        rows.append([w, isomer_ratio(7, w), isomer_ratio(7, w) / isomer_ratio(7)])
    r.table(["wait d", "ratio", "x EOB"], rows, [".0f", ".4e", ".3f"])
    lg, lm = m.lam("Lu-177"), m.lam("Lu-177m")
    r.kv("exp[(lam_g - lam_m) 14 d]", math.exp((lg - lm) * 14 * c.DAY), ".3f")
    r.line()
    r.line("Sensitivity to the unsettled Lu-177 burn-out cross section (7 d)")
    rows = []
    for fac in (0.0, 0.5, 1.0, 2.0):
        s = fac * m.act("sigma_lu177")
        rows.append([fac, s, isomer_ratio(7, sigma177=s)])
    r.table(["factor", "sigma b", "ratio at EOB"], rows, [".1f", ".0f", ".4e"])
    r.line()
    r.kv("Yb route: upper bound of the ratio", indirect_upper_bound(), ".2e")
    r.kv("Yb route: whole chain followed, EOB", indirect_full(), ".1e")
    r.kv("Direct route / Yb-route bound", isomer_ratio(7) / indirect_upper_bound(),
         ".2e")
    r.save("companion/ch25/expected/l_f_isomer.txt")
    tt = np.linspace(0.5, 28, 56)
    write_csv("diagrams/data/ch25-isomer.csv", ["t_d", "ratio"],
              [[t, isomer_ratio(t)] for t in tt], ".6g")


if __name__ == "__main__":
    main()
