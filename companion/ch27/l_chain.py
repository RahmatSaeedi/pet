"""Lessons 2-3: independent versus cumulative yield and the arrival fraction."""
from __future__ import annotations

import math

import common as c
from common import data, model
from homayoun.report import Report, write_csv


# [start: sums]
def sums():
    fy = c.ND["fission_yields"]["U-235"]
    mo = [fy[k]["ind"] for k in ("Mo-99", "Nb-99", "Nb-99m")] + [fy["Zr-99"]["cum"]]
    i = [fy[k]["ind"] for k in ("I-131", "Te-131", "Te-131m")] + [fy["Sb-131"]["cum"]]
    return sum(mo), fy["Mo-99"]["cum"], sum(i), fy["I-131"]["cum"], mo, i
# [end: sums]


# [start: arrival]
def arrival_table():
    ts = [(60.0, "1 min"), (600.0, "10 min"), (1800.0, "30 min"),
          (3600.0, "1 h"), (6 * 3600.0, "6 h"), (24 * 3600.0, "24 h"),
          (48 * 3600.0, "48 h"), (5 * 86400.0, "5 d"), (7 * 86400.0, "7 d")]
    return [(lab, model.arrival_fraction("mo99", t),
             model.arrival_fraction("i131", t))
            for t, lab in ts]
# [end: arrival]


def mean_delay(kind: str) -> float:
    """Yield-weighted mean time (s) a mass-chain atom needs to reach the
    last member: sum over members of (source share) x (time through the
    chain below it). Computed from the chain matrix by the first-passage
    time of each source (1/lam sums along the branching paths)."""
    names, a, s = model._chain(kind)
    n = len(s)
    # mean time to absorption into the last member from each state:
    # t_i = (1 + sum_j p_ij t_j) / out_i with p_ij = a[j,i]/out_i,
    # solved as a linear system (last state has t = 0).
    out = -a.diagonal()
    m = n - 1
    mat = [[0.0] * m for _ in range(m)]
    rhs = [0.0] * m
    for i in range(m):
        mat[i][i] = 1.0
        rhs[i] = 1.0 / out[i]
        for j in range(m):
            if j != i:
                mat[i][j] -= a[j, i] / out[i]
    import numpy as np
    t = np.linalg.solve(np.array(mat), np.array(rhs))
    w = s[:m] / s.sum()
    return float((w * t).sum())


def main():
    smo, cmo, si, ci, mo, i = sums()
    r = Report()
    r.line("Lesson 2: cumulative yield = sum of the yields above it")
    r.line("A = 99 (U-235, thermal, ENDF/B-VIII.0)")
    r.table(["term", "yield"], [["Y_ind Mo-99", mo[0]], ["Y_ind Nb-99", mo[1]],
            ["Y_ind Nb-99m", mo[2]], ["Y_cum Zr-99", mo[3]],
            ["sum", smo], ["Y_cum Mo-99 (file)", cmo]], ["s", ".7f"])
    r.line()
    r.line("A = 131")
    r.table(["term", "yield"], [["Y_ind I-131", i[0]], ["Y_ind Te-131", i[1]],
            ["Y_ind Te-131m", i[2]], ["Y_cum Sb-131", i[3]],
            ["sum", si], ["Y_cum I-131 (file)", ci]], ["s", ".7f"])
    r.save("companion/ch27/expected/l_chain_sums.txt")
    r = Report()
    r.line("Lesson 2: arrival fraction of the cumulative yield (constant F)")
    r.line("atoms present / atoms if Y_cum were available at once")
    tab = arrival_table()
    r.table(["time", "Mo-99", "I-131"], [list(x) for x in tab],
            ["s", ".4f", ".4f"])
    r.line()
    r.kv("mean delay of an A=99 atom", mean_delay("mo99"), ".1f", "s")
    r.kv("mean delay of an A=131 atom", mean_delay("i131"), ".0f", "s")
    ch = c.ND["chains27"]
    fy = c.ND["fission_yields"]["U-235"]
    via_m = fy["Te-131m"]["ind"] + ch["sb131_to_te131m"]["value"] * fy["Sb-131"]["cum"]
    r.kv("share of A=131 through Te-131m", via_m / c.ND["fission_yields"]["U-235"]["I-131"]["cum"], ".4f")
    r.kv("share of A=99 through Nb-99m",
         (fy["Nb-99m"]["ind"] + ch["zr99_to_nb99m"]["value"] * fy["Zr-99"]["cum"])
         / c.Y_MO, ".4f")
    r.save("companion/ch27/expected/l_chain_arrival.txt")


if __name__ == "__main__":
    main()
