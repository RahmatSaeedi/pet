"""Lesson g-tradeoff: yield, purity, target consumption and specific activity
against the irradiation length, Lu-177 direct route in the trap.
Output: expected/l_g_trade.txt, diagrams/data/ch25-trade.csv
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

import common as c
from common import Report, m, data
from homayoun.report import write_csv

RATIO_LIMIT = 3.0e-4        # teaching limit on A(177m)/A(177) at delivery


# [start: solve]
def state(T_d, sigma177=None):
    """Quantities at the end of T_d days (and at delivery)."""
    sc = c.lu_direct(sigma177=sigma177)
    a = c.lu_atoms(sc)
    net = c.lu_network(sc)
    n = net.advance([a["n175"], a["n176"], 0, 0], T_d * c.DAY, True)
    dv = data.reg("ch25.delivery")
    t_del = (dv["cool_h"] + dv["ship_h"]) * c.HOUR
    nd = net.advance(n, t_del, False)
    lam, lm = sc["lam177"], sc["lam177m"]
    return dict(A_eob=n[2] * lam, A_del=nd[2] * lam,
                ratio_del=nd[3] * lm / (nd[2] * lam),
                ratio_eob=n[3] * lm / (n[2] * lam),
                burnt=1.0 - n[1] / a["n176"], a=a, sc=sc,
                sa=c.sa_lu_left(n), sa_del=c.sa_lu_left(nd),
                frac=c.lu_left(n)["x177"])


def t_for_ratio(limit):
    """Longest irradiation (d) whose ratio at delivery stays below `limit`."""
    g = lambda T: state(T)["ratio_del"] - limit
    return brentq(g, 1.0, 60.0)
# [end: solve]


def main():
    r = Report()
    tau = float(data.reg("ch25.delivery")["turnaround_d"])
    rows = []
    for T in (1, 2, 3, 5, 7, 10, 14, 21, 28):
        s = state(T)
        rows.append([T, s["A_del"] / 1e12, s["A_del"] / 1e12 / (T + tau),
                     100 * s["burnt"], s["sa"], 100 * s["frac"],
                     s["ratio_del"]])
    r.line("Direct route, 10 mg Lu at 60 % Lu-176, trap; delivery = +60 h")
    r.table(["T d", "A_del TBq", "TBq/(T+1d)", "Lu176 used %", "SA GBq/mg",
             "N177/NLu %", "177m/177"], rows,
            [".0f", ".3f", ".3f", ".1f", ".1f", ".2f", ".2e"])
    r.line("A_del = Lu-177 at delivery; Lu176 used = target atoms consumed;")
    r.line("SA = GBq per mg of the lutetium LEFT at EOB; 177m/177 at delivery")
    r.line()
    t_lim = t_for_ratio(RATIO_LIMIT)
    s = state(t_lim)
    r.kv("teaching limit on 177m/177 at delivery", RATIO_LIMIT, ".1e")
    r.kv("longest T meeting it", t_lim, ".2f", "d")
    r.kv("A_del at that T", s["A_del"] / 1e12, ".3f", "TBq")
    r.kv("SA of the element at EOB, that T", s["sa"], ".1f", "GBq/mg")
    r.kv("Lu-176 consumed, that T", 100 * s["burnt"], ".1f", "%")
    q = state(3.0)
    r.kv("A_del at T = 3 d (rate optimum)", q["A_del"] / 1e12, ".3f", "TBq")
    r.kv("ratio at delivery, T = 3 d", q["ratio_del"], ".2e")
    from l_c_coupled import lu_pair
    _, _, b_, a_ = lu_pair()
    ts = m.t_max(b_, a_) / c.DAY
    q = state(ts)
    r.kv(f"A_del at T = t* ({ts:.2f} d)", q["A_del"] / 1e12, ".3f", "TBq")
    r.kv("ratio at delivery, T = t*", q["ratio_del"], ".2e")
    r.save("companion/ch25/expected/l_g_trade.txt")
    tt = np.linspace(1, 28, 55)
    write_csv("diagrams/data/ch25-trade.csv",
              ["T_d", "A_del_TBq", "burnt_pct", "ratio_e4"],
              [[t, state(t)["A_del"] / 1e12, 100 * state(t)["burnt"],
                state(t)["ratio_del"] * 1e4] for t in tt], ".6g")


if __name__ == "__main__":
    main()
