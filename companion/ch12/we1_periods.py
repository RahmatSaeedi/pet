"""WE 12-1 (A): stable periods for steps of 0.1, 0.5 and 0.9 beta.

For each of the three data sets (HRR ANL families; U-235 ENDF/B-VIII.0;
U-235 Keepin) with the HRR Lambda: the stable period T from the inhour
equation (largest root), the doubling time, and the two limiting formulas.
The step is a fraction of each set's own beta (that is, in dollars).
Sensitivity: T at 0.5 beta with Lambda x 2 and with Lambda / 2.
"""
from __future__ import annotations

import numpy as np

from common import Lam_hrr, model, sets
from homayoun.report import Report, write_csv

FRACTIONS = (0.1, 0.5, 0.9)


# [start: solve]
def solve():
    rows = []
    for k in sets():
        for f in FRACTIONS:
            rho = f * k.beta
            T = model.stable_period(rho, k)
            rows.append((k.name, f, rho * 1e5, T, model.doubling_time(T),
                         model.period_small_rho(rho, k)))
    k = sets()[0]
    sens = []
    for x in (0.5, 1.0, 2.0):
        kx = model.make_set("x", k.beta_i, k.lam, k.Lam * x)
        sens.append((x, *(model.stable_period(f * k.beta, kx)
                          for f in FRACTIONS)))
    return rows, sens
# [end: solve]


def main():
    rows, sens = solve()
    r = Report()
    r.line(f"Stable period T after a step of f x beta (Lambda = {Lam_hrr() * 1e6:.2f} us)")
    r.table(["set", "f", "rho pcm", "T s", "T_d s", "small-rho s"], rows,
            ["s", ".1f", ".1f", ".5g", ".5g", ".5g"])
    r.line()
    r.line("Sensitivity to the generation time (HRR families)")
    r.table(["Lambda x", "T(0.1b) s", "T(0.5b) s", "T(0.9b) s"], sens,
            [".1f", ".5g", ".5g", ".5g"])
    r.save("companion/ch12/expected/we1_periods.txt")
    k = sets()[0]
    t = np.linspace(0.0, 10.0, 501)
    cols = [model.step_exact(f * k.beta, k, t) for f in FRACTIONS]
    write_csv("diagrams/data/ch12-steps.csv", ["t", "f1", "f5", "f9"],
              [[t[j], *(c[j] for c in cols)] for j in range(len(t))])


if __name__ == "__main__":
    main()
