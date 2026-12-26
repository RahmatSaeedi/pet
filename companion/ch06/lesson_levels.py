"""Lesson c-levels: compound-nucleus levels seen by a neutron. For the first
resonance of four nuclides (ENDF/B-VIII.0): CM wave number k, the unitarity
scale 4 pi/k^2, the spin factor g_J, total width, mean life hbar/Gamma and
the capture branch Gg/Gamma. Plus a numerical check of the Lorentzian area."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv

NUC = ["U-238", "Au-197", "In-115", "Co-59"]


# [start: solve]
def level(nuc):
    r = inp.resonances(nuc)
    e_r, j, gn, gg = next(x for x in r["rows"] if x[0] > 0)
    k = m.wave_number_fm(e_r, r["awr"])
    unit = 4.0 * math.pi / k ** 2 / 100.0          # fm2 -> b
    gj = m.spin_factor(j, r["spin"])
    gam = gn + gg
    return dict(nuc=nuc, e_r=e_r, k=k, unit=unit, gj=gj, gam=gam,
                tau=m.lifetime_s(gam), branch=gg / gam, spin=r["spin"], j=j,
                pk=unit * gj * gn / gam)


def lorentz_area(half_range: float, n: int = 400001) -> float:
    x = np.linspace(-half_range, half_range, n)
    return m.trapz(m.lorentz(x), x)
# [end: solve]


def main():
    lv = [level(n) for n in NUC]
    r = Report()
    r.line("First resonance: CM wave number, 4 pi/k^2, spin factor, width")
    r.line()
    r.table(["nuclide", "E_r eV", "I", "J", "k 1/fm", "4pi/k2 b", "g_J",
             "G meV", "tau s", "Gg/G"],
            [[x["nuc"], x["e_r"], x["spin"], x["j"], x["k"], x["unit"], x["gj"],
              1e3 * x["gam"], x["tau"], x["branch"]] for x in lv],
            ["s", ".4g", ".1f", ".1f", ".3e", ".4g", ".3f", ".4g", ".2e", ".3f"])
    r.line("k: neutron wave number in the CM system; tau = hbar/Gamma")
    r.line()
    r.line("Area under 1/(1+x^2) from -X to X (exact 2 arctan X; pi as X->inf)")
    r.table(["X", "numeric", "2 arctan X", "share of pi"],
            [[x, lorentz_area(x), 2 * math.atan(x), 2 * math.atan(x) / math.pi]
             for x in (1.0, 3.0, 10.0, 100.0)], [".0f", ".5f", ".5f", ".4f"])
    r.save("companion/ch06/expected/lesson_levels.txt")
    x = np.linspace(-6, 6, 241)
    # Gaussian of the same full width at half maximum (2 in units of x)
    write_csv("diagrams/data/ch06-lorentz.csv", ["x", "L", "G"],
              [[a, float(m.lorentz(a)), 2.0 ** (-a * a)] for a in x], ".5g")


if __name__ == "__main__":
    main()
