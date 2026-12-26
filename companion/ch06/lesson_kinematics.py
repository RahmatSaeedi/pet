"""Lesson 6-e: elastic-scattering kinematics for the HRR nuclides
(alpha, xi exact and approximate, mean lab cosine, mean energy loss)."""
from __future__ import annotations

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv

NUC = ["H-1", "H-2", "Be-9", "C", "O-16", "Al-27", "U-235", "U-238"]


# [start: solve]
def solve():
    e1 = inp.reg("slowing06.E_source_eV")
    e2 = inp.reg("slowing06.E_thermal_eV")
    rows = []
    for n in NUC:
        a = inp.awr_of(n)
        x = m.xi(a)
        rows.append((n, a, m.alpha(a), x, m.xi_approx(a), m.mu_bar_lab(a),
                     m.mean_energy_loss_fraction(a), m.collisions(e1, e2, x)))
    return e1, e2, rows
# [end: solve]


def main():
    e1, e2, rows = solve()
    r = Report()
    r.line("Elastic kinematics (A = M/m_n from AME2020; C = C-12)")
    r.line()
    r.table(["nuclide", "A", "alpha", "xi", "2/(A+2/3)", "mu_lab",
             "<dE>/E", f"n {e1:.0e}->{e2:g}"],
            [list(x) for x in rows],
            ["s", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", ".1f"])
    r.line("n = ln(E1/E2)/xi, collisions from E1 to E2 (eV) in the pure nuclide")
    r.save("companion/ch06/expected/lesson_kinematics.txt")
    a = np.logspace(0, np.log10(250), 200)
    write_csv("diagrams/data/ch06-kinematics.csv", ["A", "xi", "alpha", "approx"],
              [[x, m.xi(x), m.alpha(x), min(1.2, m.xi_approx(x))] for x in a], ".5g")
    write_csv("diagrams/data/ch06-kinematics-pts.csv", ["A", "xi"],
              [[x[1], x[3]] for x in rows], ".5g")


if __name__ == "__main__":
    main()
