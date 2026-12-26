"""Lesson 11-d-discrete: the discrete adjoint is the transpose.

(a) A three-cell one-group slab (cells 10 cm wide, phi = 0 on the faces,
collapsed fuel of A-204): the volume-integrated loss matrix A is printed
and is symmetric. (b) A two-cell two-group slab: A and F are printed with
their transposes; the downscatter entry moves from the lower-left block to
the upper-right one, the fission row becomes a column. (c) Power iteration
on (A, F) and on (A^T, F^T) for the two-group reflected slab: the same k.
"""
from __future__ import annotations

import numpy as np

from common import model
from homayoun.report import Report
from slabs import bare_1g, fuel_2g, reflected


def fmt_matrix(r, title, M):
    r.line(title)
    for row in np.asarray(M):
        r.line("  " + " ".join(f"{v:9.5f}" for v in row))


# [start: solve]
def solve():
    m1, _, _ = bare_1g()
    three = model.slab_mesh([(30.0, 3, m1)])
    A3, F3 = model.operators(three)
    f2 = fuel_2g()
    two = model.slab_mesh([(20.0, 2, f2)])
    A2, F2 = model.operators(two)
    mesh, _, _ = reflected(2)
    s = model.solve(mesh)
    return m1, A3.toarray(), f2, A2.toarray(), F2.toarray(), s
# [end: solve]


def main():
    m1, A3, f2, A2, F2, s = solve()
    r = Report()
    r.line(f"(a) one group, 3 cells of 10 cm: D = {m1.D[0]:.4f} cm, "
           f"Sa = {m1.sa[0]:.6f} 1/cm")
    fmt_matrix(r, "A (per cm2 of slab face):", A3)
    r.kv("max |A - A^T|", float(np.abs(A3 - A3.T).max()), ".1e")
    r.line()
    r.line(f"(b) two groups, 2 cells of 10 cm: S12 = {f2.s[0][1]:.5f}, "
           f"nSf = {f2.nsf[0]:.5f}, {f2.nsf[1]:.5f}")
    r.line("    unknowns: (phi1 cell 1, phi1 cell 2, phi2 cell 1, phi2 cell 2)")
    fmt_matrix(r, "A:", A2)
    fmt_matrix(r, "A^T:", A2.T)
    fmt_matrix(r, "F:", F2)
    r.line()
    r.line("(c) water-reflected two-group slab, power iteration:")
    r.kv("k from (A, F)", s["k"], ".8f")
    r.kv("k from (A^T, F^T)", s["ka"], ".8f")
    r.kv("iterations forward / adjoint", f"{s['it']} / {s['ita']}")
    r.save("companion/ch11/expected/l_discrete.txt")


if __name__ == "__main__":
    main()
