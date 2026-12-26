"""Chapter 10 worked-example hand checks (section m).

  lesson_m_kroot.txt  WE 10-1: the k of the 15 cm water-reflected slab found
                      by a secant step on the reduced determinant d(k)
                      (eq-ch10-reduced) at fixed half-thickness.
"""
from __future__ import annotations

import math

from slabcase import mats, thickness, test_halfwidth
from common import model
from homayoun.report import Report


# [start: kroot]
def kroot(k1=1.25, k2=1.28):
    """Reduced determinant at two trial k and one secant step in k."""
    f, refl = mats()
    w, t, a = refl["water"], thickness(), test_halfwidth()
    rows = []
    for k in (k1, k2):
        mu2, nu2 = model.bucklings(f, k)
        rows.append((k, mu2, nu2, model.slab_reduced_det(f, w, a, t, k)))
    (ka, _, _, da), (kb, _, _, db) = rows
    k3 = kb - db * (kb - ka) / (db - da)
    d3 = model.slab_reduced_det(f, w, a, t, k3)
    return rows, k3, d3, model.slab_k(f, w, a, t)
# [end: kroot]


def main():
    rows, k3, d3, k_exact = kroot()
    r = Report()
    r.line("Slab a = 15 cm, water 24.3 cm, fresh LEU with transverse leakage")
    r.line("reduced determinant d(k) at two trial k; one secant step")
    r.table(["k", "mu^2 cm^-2", "nu^2 cm^-2", "d(k)"],
            [[k, m, n, f"{d:+.4e}"] for k, m, n, d in rows],
            [".5f", ".6f", ".5f", "s"])
    r.kv("secant estimate k3", k3, ".5f")
    r.kv("d(k3)", f"{d3:+.3e}")
    r.kv("root (bracketing, 1e-13)", k_exact, ".6f")
    r.save("companion/ch10/expected/lesson_m_kroot.txt")


if __name__ == "__main__":
    main()
