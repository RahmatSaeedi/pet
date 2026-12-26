"""Lesson 8-d: fast non-leakage, age-diffusion versus two-group form.

P_FNL = exp(-B^2 tau) and 1/(1 + B^2 tau) as functions of x = B^2 tau, with
the relative difference; plot data for the figure.
"""
from __future__ import annotations

import numpy as np

from common import model
from homayoun.report import Report, write_csv

XS = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5]


# [start: solve]
def solve():
    rows = []
    for x in XS:
        a = model.fast_nonleakage_age(x, 1.0)
        g = model.fast_nonleakage_group(x, 1.0)
        rows.append((x, a, g, g / a - 1.0))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.table(["B2 tau", "exp(-B2 tau)", "1/(1+B2 tau)", "rel. diff"],
            [list(x) for x in rows], [".2f", ".4f", ".4f", "+.4f"])
    r.save("companion/ch08/expected/nonleak.txt")
    xs = np.linspace(0.0, 1.6, 81)
    write_csv("diagrams/data/ch08-nonleak.csv", ["x", "age", "grp"],
              [[x, model.fast_nonleakage_age(x, 1.0), model.fast_nonleakage_group(x, 1.0)]
               for x in xs])


if __name__ == "__main__":
    main()
