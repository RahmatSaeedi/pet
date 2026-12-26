r"""Plot data of the Chapter 69 figures (diagrams/data/ch69-*.csv).  Raw strings only."""
import math
import os
import sys

import numpy as np

import common as c

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # other chapters hold an l_sched too
import l_cost as lc
import l_eighty as pz
import l_lessons as ll
import l_sched as ls
import model as m
from homayoun.report import write_csv


def csv(name):
    return f"diagrams/data/ch69-{name}.csv"


def main():
    # opening and answer
    rows = []
    for rho in [i / 20 for i in range(20)] + [0.97, 0.98, 0.99, 0.995, 0.999, 1.0]:
        rows.append([rho, pz.base(rho, 100000)[0] if rho < 1 else pz.PB, pz.all_kept(pz.PB, pz.K, rho)])
    write_csv(csv("answer"), ["rho", "money", "dates"], rows)
    # class 3 band as a curve
    s, med = m.lognormal_from_band(-.20, .30, .80)
    E = 17.388
    write_csv(csv("band"), ["x", "F"], [[x / 10, m.Phi(math.log(x / 10 / E / med) / s)] for x in range(110, 301, 2)])
    # total of the six lines, independent: histogram
    rng = np.random.default_rng(69021)
    X = m.sample_lines(rng, lc.MEDS, lc.SDS, 0.0, 400000).sum(axis=1)
    h, e = np.histogram(X, bins=np.arange(10, 21.01, 0.25), density=True)
    write_csv(csv("sum"), ["x", "f"], [[(e[i] + e[i + 1]) / 2, h[i]] for i in range(len(h))])
    # contingency against confidence, whole model (same call as the lesson's program)
    rng = np.random.default_rng(69022)
    n = 400000
    s3 = m.sample_lines(rng, lc.MEDS, lc.SDS, c.UNC["rho_base"], n).sum(axis=1) * lc.MULT
    T = s3 + m.sample_risks(rng, c.RSK["register"], n)
    write_csv(csv("contin"), ["p", "c"], [[p / 100, float(np.quantile(T, p / 100)) - E] for p in range(30, 97)])
    write_csv(csv("spread"), ["n", "r0", "r3", "r6"], [[k, ll.rel(0, k), ll.rel(.3, k), ll.rel(.6, k)] for k in range(1, 31)])
    # campus network: probability of being finished by a day
    A, B = np.sort(ls.CC[0.0][4]), np.sort(ls.CC[0.6][4])
    f = lambda S, t: float(np.searchsorted(S, t, side="right") / len(S))
    write_csv(csv("dates"), ["t", "r0", "r6"], [[t, f(A, t), f(B, t)] for t in range(300, 641, 5)])
    write_csv(csv("rates"), ["t", "r5", "r7", "r8"], [[t, 1.05 ** -t, 1.07 ** -t, 1.08 ** -t] for t in range(41)])
    F = c.C5["capex"]["B"] * 1e6 * m.crf(.08, 20) + c.C5["fixed"]["B"] * 1e6
    FA = c.C5["capex"]["A"] * 1e6 * m.crf(.08, c.C5["life"]["A"]) + c.C5["fixed"]["A"] * 1e6
    write_csv(csv("util"), ["D", "own", "buy"], [[D / 1000, F / D + c.C5["var"]["B"], FA / D + c.C5["var"]["A"]] for D in range(2000, 20001, 250)])
    fit = lc.fit
    y = lambda S, k: math.exp(fit["a"] + fit["n"] * math.log(S) + k * m.predict_se(fit, S))
    write_csv(csv("scale"), ["S", "C", "lo", "hi"], [[S, y(S, 0), y(S, -2), y(S, 2)] for S in [40 * 2 ** (i / 4) for i in range(28)]])
    L = ls.fams["lognormal"][1]
    st, ea = c.DLY["standby_Mcu_per_d"] * 1000, c.DLY["early_cost_Mcu_per_d"] * 1000
    write_csv(csv("announce"), ["D", "late", "early", "sum"], [[D, st * float(np.maximum(L - D, 0).mean()), ea * float(np.maximum(D - L, 0).mean()),
              st * float(np.maximum(L - D, 0).mean()) + ea * float(np.maximum(D - L, 0).mean())] for D in range(400, 551, 5)])


if __name__ == "__main__":
    main()
