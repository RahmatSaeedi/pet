"""Lesson 8-b: elastic-collision constants and the xi of mixtures.

For the moderator nuclides and two heavy nuclides: alpha, the largest
lethargy gain, xi, the mean lab cosine and the average number of collisions
from 2 MeV to 1 eV and to 0.0253 eV. Then xi-bar of H2O and D2O with the
ENDF/B-VIII.0 elastic cross sections at 1 eV and at 1 MeV.
"""
from __future__ import annotations

from common import MASS_RATIO, moderator, model, xs_func
from homayoun.report import Report

NUCS = ["H-1", "H-2", "Be-9", "C-12", "O-16", "Al-27", "U-238"]


# [start: solve]
def solve():
    rows = []
    for n in NUCS:
        A = MASS_RATIO[n]
        x = model.xi(A)
        rows.append((n, A, model.alpha(A), model.max_lethargy_gain(A), x,
                     model.mu0_lab(A), model.collisions(2e6, 1.0, x),
                     model.collisions(2e6, 0.0253, x)))
    mix = []
    for name in ("H2O", "D2O"):
        comp = moderator(name)["nuclides"]
        for E in (1.0, 1.0e6):
            s = [N * float(xs_func(nu)(E)) for nu, N in comp]
            x = [model.xi(MASS_RATIO[nu]) for nu, _ in comp]
            xb = model.xi_mixture(s, x)
            mix.append((name, E, xb, model.collisions(2e6, 0.0253, xb)))
    return rows, mix
# [end: solve]


def main():
    rows, mix = solve()
    r = Report()
    r.line("Elastic scattering, isotropic in the CM frame (A = mass number)")
    r.line()
    r.table(["nuclide", "A", "alpha", "eps", "xi", "mu0", "n 2MeV>1eV", "n >0.0253"],
            [[n, A, a, (e if e != float("inf") else "inf"), x, m, c1, c2]
             for n, A, a, e, x, m, c1, c2 in rows],
            ["s", ".4f", ".4f", ".4f", ".4f", ".4f", ".1f", ".1f"])
    r.line()
    r.line("xi-bar of molecules from ENDF/B-VIII.0 elastic cross sections")
    r.table(["moderator", "E (eV)", "xi-bar", "n 2MeV>0.0253"],
            [list(x) for x in mix], ["s", ".0e", ".4f", ".1f"])
    r.save("companion/ch08/expected/kinematics.txt")


if __name__ == "__main__":
    main()
