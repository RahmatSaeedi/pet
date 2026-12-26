"""Lesson 8-b: slowing down in hydrogen with a 1/v absorber (exact result).

Pure hydrogen at the H density of water, constant Sigma_s (ENDF/B-VIII.0
value at 1 eV) and an absorber with Sigma_a(E) = Sigma_a(1 eV)/sqrt(E/1 eV).
Monoenergetic source at 10 keV; escape probability to 1 eV by the exact
formula q = S c(0) exp(-int Sigma_a/Sigma_t du), by the numerical solver,
and by the weak-absorption form exp(-int Sigma_a/(xi Sigma_s) du).
"""
from __future__ import annotations

import math

import numpy as np

from common import model, moderator, xs_func
from homayoun.report import Report

RATIOS = [0.001, 0.01, 0.05, 0.2, 1.0]      # Sigma_a/Sigma_s at 1 eV
E0, E1 = 1.0e4, 1.0


# [start: solve]
def solve():
    NH = dict(moderator("H2O")["nuclides"])["H-1"]
    Ss = NH * model.BARN * float(xs_func("H-1")(1.0))
    u = model.make_mesh(E0, E1, [(E1, 1.0e-3)])
    E = E0 * np.exp(-0.5 * (u[:-1] + u[1:]))
    src = np.zeros(len(E))
    src[0] = 1.0
    rows = []
    for r in RATIOS:
        Sa = r * Ss / np.sqrt(E / 1.0)
        sc = [(1.0, np.full(len(E), Ss))]
        phi, q, _ = model.slowing_down(u, sc, Sa, src)
        mid = 0.5 * (u[:-1] + u[1:])
        c0 = 1.0 / (1.0 + r * E0 ** -0.5)       # Sigma_s/Sigma_t at the source
        # closed form: int Sa/St du = 2 ln((1 + r x1)/(1 + r x0)), x = E^-1/2
        x0, x1 = E0 ** -0.5, E1 ** -0.5
        exact = c0 * ((1 + r * x0) / (1 + r * x1)) ** 2
        weak = math.exp(-float(np.trapezoid(Sa / Ss, mid)))
        rows.append((r, float(q[-1]), exact, weak))
    return Ss, rows
# [end: solve]


def main():
    Ss, rows = solve()
    r = Report()
    r.kv("Sigma_s of H in water (1 eV)", Ss, ".4f", "1/cm")
    r.line(f"Escape probability from {E0:g} eV to {E1:g} eV")
    r.table(["Sa/Ss at 1 eV", "numeric", "exact", "weak-abs."],
            [list(x) for x in rows], [".3f", ".5f", ".5f", ".5f"])
    r.save("companion/ch08/expected/hydrogen.txt")


if __name__ == "__main__":
    main()
