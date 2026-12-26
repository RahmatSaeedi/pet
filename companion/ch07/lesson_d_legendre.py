"""Lesson d-legendre: orthogonality of P_0 ... P_3, the Legendre expansion
of f(mu) = e^mu (the box's example) truncated after P_1 and after P_2, and
the plot data of the four polynomials."""
from __future__ import annotations

import math

import numpy as np

import common  # noqa: F401  (puts companion/ on sys.path)
import lib_d
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    gram = [[lib_d.overlap(l, m) for m in range(4)] for l in range(4)]
    a = [lib_d.coefficient(np.exp, l) for l in range(3)]
    rows = []
    for mu in (-1.0, 0.0, 1.0):
        p1 = a[0] + a[1] * mu
        p2 = p1 + a[2] * float(lib_d.legendre(2, mu))
        rows.append((mu, math.exp(mu), p1, p2))
    return gram, a, rows
# [end: solve]


def main():
    gram, a, rows = solve()
    r = Report()
    r.line("Overlap integrals int P_l P_m dmu on [-1, 1]")
    r.table(["l \\ m", "0", "1", "2", "3"],
            [[str(l)] + [abs(x) if abs(x) < 1e-14 else x for x in g]
             for l, g in enumerate(gram)], ["s"] + [".4f"] * 4)
    r.kv("2/(2l+1) for l = 0, 1, 2, 3",
         ", ".join(f"{2 / (2 * l + 1):.4f}" for l in range(4)))
    r.line()
    r.line("Expansion of f(mu) = e^mu")
    for l, x in enumerate(a):
        r.kv(f"a_{l} = (2l+1)/2 int f P_{l} dmu", x, ".4f")
    r.table(["mu", "e^mu", "P1 series", "P2 series"],
            [list(x) for x in rows], [".1f", ".4f", ".4f", ".4f"])
    r.save("companion/ch07/expected/lesson_d_legendre.txt")
    mu = np.linspace(-1.0, 1.0, 201)
    write_csv("diagrams/data/ch07-d-legendre.csv", ["mu", "p0", "p1", "p2", "p3"],
              [[m] + [float(lib_d.legendre(l, m)) for l in range(4)] for m in mu])


if __name__ == "__main__":
    main()
