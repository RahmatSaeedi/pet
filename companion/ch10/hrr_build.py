"""Lesson e: building the equivalent HRR cylinder step by step (A-181),
fresh LEU fuel, H_ext = 76 cm. Each step changes one thing:
  1. bare fuel cylinder of 26 positions (R = 22.72 cm);
  2. the same with the 24.3 cm water reflector;
  3. 25 fuel positions + the central water trap (area kept, R = 22.72 cm);
  4. as 3 with a graphite row (7.7 cm) before the water (all round);
against ANL's x-y keff of the fresh core.
"""
from __future__ import annotations

import math

from common import (bz2, data, fuel, hrr_solve, model, position_area,
                    refl_width, trap_radius_one_position, water)
from we3_trap import graphite_faces_solve
from homayoun.report import Report


# [start: solve]
def solve():
    f, w = fuel("bu0"), water()
    r26 = math.sqrt(26 * position_area() / math.pi)
    tol = data.reg("ch10.tol_k")
    s1 = model.fd_solve([(f, r26)], "cyl", 0.1, bz2(), "zero", tol)
    s2 = model.fd_solve([(f, r26), (w, refl_width())], "cyl", 0.1, bz2(),
                        "zero", tol)
    rt = trap_radius_one_position()
    s3, _ = hrr_solve(rt)
    s4, _ = graphite_faces_solve(rt)
    steps = [("bare, 26 fuel positions", s1.k),
             ("+ water reflector 24.3 cm", s2.k),
             ("25 fuel + central water trap", s3.k),
             ("+ graphite row before the water", s4.k)]
    return r26, steps, data.reg("hrr_anl.keff_leu_fresh")
# [end: solve]


def main():
    r26, steps, k_anl = solve()
    r = Report()
    r.line(f"Equivalent cylinder, R(26 positions) = {r26:.3f} cm, fresh LEU")
    rows, prev = [], None
    for name, k in steps:
        d = "" if prev is None else f"{1e5 * model.reactivity(k, prev):+.0f}"
        rows.append([name, k, d])
        prev = k
    r.table(["step", "k", "d rho pcm"], rows, ["s", ".5f", "s"])
    r.kv("ANL x-y keff, fresh core", k_anl, ".5f")
    r.save("companion/ch10/expected/hrr_build.txt")


if __name__ == "__main__":
    main()
