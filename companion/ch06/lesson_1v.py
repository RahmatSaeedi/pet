"""Lesson 6-c: the 1/v law tested on ENDF/B-VIII.0 resonance parameters.

Capture cross sections at 0 K are rebuilt as sums of single-level terms
(eq-ch06-slbw-sum). The program prints the reconstructed 2200 m/s values
against the data file and the ratio sigma(E) sqrt(E) / (sigma0 sqrt(E0)),
which is 1 for a pure 1/v absorber, and splits the 0.0253 eV value into
the first level, the other positive levels and the bound levels. (The
figure data ch06-xs-energy.csv are written by lesson_resonances.py.)
"""
from __future__ import annotations

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report

NUC = ["Au-197", "Co-59", "U-238", "In-115", "Cd-113", "Lu-176"]
E_TEST = [0.001, 0.01, 0.0253, 0.1, 0.3]


# [start: solve]
def sigma_c(nuc, e):
    r = inp.resonances(nuc)
    return m.slbw_capture(np.atleast_1d(e), r["rows"], r["awr"], r["spin"])


def solve():
    rows = []
    for n in NUC:
        s0 = float(sigma_c(n, m.E0)[0])
        ratio = [float(sigma_c(n, e)[0]) * np.sqrt(e / m.E0) / s0
                 for e in E_TEST]
        e71 = inp.xs_entry(n, "sigma_g").get("endf71", float("nan"))
        rows.append((n, s0, inp.xs(n, "sigma_g"), e71, ratio))
    return rows
# [end: solve]


def shares():
    """Split the rebuilt 0.0253 eV capture into the first positive level,
    the other positive levels and the bound (negative-energy) levels."""
    out = []
    for n in ["U-238", "Au-197", "Co-59"]:
        r = inp.resonances(n)
        neg = [x for x in r["rows"] if x[0] <= 0.0]
        pos = sorted(x for x in r["rows"] if x[0] > 0.0)

        def s(rows):
            if not rows:
                return 0.0
            return float(m.slbw_capture(np.array([m.E0]), rows, r["awr"],
                                        r["spin"])[0])
        first, other, bound = s(pos[:1]), s(pos[1:]), s(neg)
        out.append([n, len(neg), first, other, bound, first + other + bound])
    return out


def main():
    rows = solve()
    r = Report()
    r.line("0 K capture at 0.0253 eV rebuilt from the stored l = 0 levels")
    r.line("(ENDF/B-VIII.0) against the data file value and ENDF/B-VII.1")
    r.line()
    r.table(["nuclide", "rebuilt b", "data b", "diff %", "VII.1 b", "diff %"],
            [[n, s, d, 100 * (s / d - 1), e, 100 * (s / e - 1)]
             for n, s, d, e, _ in rows],
            ["s", ".5g", ".5g", "+.2f", ".5g", "+.2f"])
    r.line()
    r.line("1/v test: sigma(E) sqrt(E) / (sigma0 sqrt(E0)) at E (eV)")
    r.table(["nuclide"] + [f"{e:g}" for e in E_TEST],
            [[n] + q for n, _, _, _, q in rows], ["s"] + [".3f"] * len(E_TEST))
    r.line()
    r.line("Thermal capture by level group")
    r.line("capture at 0.0253 eV (b) from the first positive level, the other")
    r.line("positive levels and the bound levels (E_r < 0)")
    r.table(["nuclide", "n bound", "first", "other pos", "bound", "total"],
            shares(), ["s", "d", ".4g", ".4g", ".4g", ".5g"])
    r.save("companion/ch06/expected/lesson_1v.txt")


if __name__ == "__main__":
    main()
