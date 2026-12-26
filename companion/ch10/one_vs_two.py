"""Lesson c: one-group, modified one-group and two-group k of bare
cylinders (H_ext = 76 cm) of growing radius, fresh LEU fuel. The two-group
formula is exact for a bare homogeneous core; the others are
approximations whose error grows as leakage grows.
"""
from __future__ import annotations

from common import fuel, height_ext, model
from homayoun.report import Report

RADII = [10.0, 15.0, 20.0, 22.72, 30.0, 40.0, 60.0]


# [start: solve]
def solve():
    f = fuel("bu0")
    l1, l2, m2 = model.lengths(f)
    rows = []
    for rad in RADII:
        b2 = model.cylinder_buckling(rad, height_ext())
        k2 = model.k_bare(f, b2)
        km = model.k_modified_one_group(f, b2)
        k1 = model.kinf(f) / (1 + l2 * b2)        # thermal-only one-group
        rows.append((rad, b2, k2, km, k1, (km - k2) / k2, (k1 - k2) / k2))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Bare cylinder, H_ext = 76 cm, fresh LEU fuel")
    r.line("k2: two-group; kM: k_inf/(1+M^2 B^2); k1: k_inf/(1+L2^2 B^2)")
    r.table(["R cm", "B^2 cm^-2", "k2", "kM", "k1", "kM err", "k1 err"],
            [[a, b, c, d, e, f"{g:+.4f}", f"{h:+.4f}"]
             for a, b, c, d, e, g, h in rows],
            [".2f", ".5f", ".4f", ".4f", ".4f", "s", "s"])
    r.line("kM err, k1 err: relative errors (k - k2)/k2")
    r.save("companion/ch10/expected/one_vs_two.txt")


if __name__ == "__main__":
    main()
