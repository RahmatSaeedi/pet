"""Lesson h-buckling: critical volume of bare shapes with the same buckling,
and how flat the finite-cylinder volume is around its optimum H/R."""
from __future__ import annotations

import math

from common import model
from homayoun.report import Report

RATIOS = [1.0, 1.5, 1.82, None, 2.5, 4.0]


# [start: solve]
def cyl_volume(b2, hr):
    """Volume of the finite cylinder with H = hr R and buckling b2."""
    r = math.sqrt((model.J0_ZERO ** 2 + (math.pi / hr) ** 2) / b2)
    return math.pi * r * r * hr * r


def solve(b2=1.0):
    r_opt, h_opt = model.min_volume_cylinder(b2)
    v_opt = math.pi * r_opt ** 2 * h_opt
    sphere = 4 / 3 * math.pi * model.critical_size("sphere", b2) ** 3
    cube = model.critical_size("cube", b2) ** 3
    rows = []
    for hr in RATIOS:
        hr = h_opt / r_opt if hr is None else hr
        rows.append((hr, cyl_volume(b2, hr) / v_opt))
    return h_opt / r_opt, v_opt, sphere, cube, rows
# [end: solve]


def main():
    hr, v_opt, sphere, cube, rows = solve()
    r = Report()
    r.line("Same buckling B^2 = 1 (volumes scale as B^-3)")
    r.kv("least-volume cylinder H/R", hr, ".4f")
    r.kv("sphere volume", sphere, ".2f")
    r.kv("cube volume", cube, ".2f")
    r.kv("least-volume cylinder volume", v_opt, ".2f")
    r.kv("cylinder / sphere", v_opt / sphere, ".4f")
    r.kv("cube / sphere", cube / sphere, ".4f")
    r.line()
    r.table(["H/R", "V / V_min"], [list(x) for x in rows], [".4f", ".5f"])
    r.save("companion/ch07/expected/minvol.txt")


if __name__ == "__main__":
    main()
