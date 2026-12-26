"""WE 12-3 (N): the six-group inhour curve.

rho(T) = Lambda/T + sum beta_i/(1 + lambda_i T) for the three data sets,
in dollars (each set's own beta) and in pcm, for periods from 5 ms to
10^4 s. Table: the reactivity that gives T = 1, 10, 100 and 1000 s, and
the reactivity at T = 10 s for Lambda x 0.5 / x 2. Writes the curve.
"""
from __future__ import annotations

import numpy as np

from common import Lam_hrr, model, sets
from homayoun.report import Report, write_csv

T_TAB = (1.0, 10.0, 100.0, 1000.0)


# [start: solve]
def solve():
    rows = []
    for k in sets():
        rho = [model.rho_from_period(T, k) for T in T_TAB]
        rows.append((k.name, *(r * 1e5 for r in rho),
                     *(r / k.beta for r in rho)))
    k = sets()[0]
    lam_s = [(x, model.rho_from_period(10.0, model.make_set(
        "x", k.beta_i, k.lam, k.Lam * x)) * 1e5) for x in (0.5, 1.0, 2.0)]
    return rows, lam_s
# [end: solve]


def main():
    rows, lam_s = solve()
    r = Report()
    r.line(f"Reactivity for a given stable period (Lambda = {Lam_hrr() * 1e6:.2f} us)")
    r.table(["set", "pcm 1 s", "10 s", "100 s", "1000 s"],
            [x[:5] for x in rows], ["s", ".2f", ".2f", ".3f", ".4f"])
    r.line()
    r.table(["set", "$ 1 s", "10 s", "100 s", "1000 s"],
            [(x[0], *x[5:]) for x in rows], ["s", ".4f", ".4f", ".5f", ".6f"])
    r.line()
    r.line("HRR families, T = 10 s, generation time scaled")
    r.table(["Lambda x", "rho pcm"], lam_s, [".1f", ".4f"])
    r.save("companion/ch12/expected/we3_inhour.txt")
    T = np.logspace(np.log10(0.005), 4, 200)
    ks = sets()
    write_csv("diagrams/data/ch12-inhour.csv", ["T", "hrr", "endf", "keepin"],
              [[t] + [model.rho_from_period(t, k) / k.beta for k in ks] for t in T])


if __name__ == "__main__":
    main()
