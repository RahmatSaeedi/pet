"""Lesson i-bound: free-atom against rigidly bound scattering. For a nucleus
held fixed in a lattice the scattering length refers to the reduced mass
of neutron + whole crystal, so sigma_bound = sigma_free ((A+1)/A)^2.
Free-atom values: Atlas 2006 (0 K elastic); bound: Sears 1992."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report

NUC = ["H-1", "H-2", "Be-9", "C", "O-16", "Al-27", "U-238"]


# [start: solve]
def solve():
    rows = []
    for n in NUC:
        a = inp.awr_of(n)
        fr, bd = inp.xs(n, "sigma_s_free"), inp.xs(n, "sigma_s_bound")
        pred = fr * m.bound_factor(a)
        rows.append((n, a, fr, m.bound_factor(a), pred, bd, 100 * (pred / bd - 1)))
    return rows
# [end: solve]


def main():
    r = Report()
    r.line("Free-atom vs bound scattering cross sections (b)")
    r.line()
    r.table(["nuclide", "A", "free", "((A+1)/A)^2", "predicted", "Sears bound",
             "diff %"], [list(x) for x in solve()],
            ["s", ".3f", ".4g", ".4f", ".4g", ".4g", "+.2f"])
    r.line("predicted = free x ((A+1)/A)^2")
    r.save("companion/ch06/expected/lesson_bound.txt")


if __name__ == "__main__":
    main()
