"""Lesson g: managing the power peak next to the trap with burned fuel.
The benchmark's BOL map places the most-burned elements around the trap.
Equivalent cylinder (A-181) with the trap, and a fuel annulus split into an
inner ring (A-191: area of 6 positions) and the rest. Three loadings:
all 9.94 % fuel; inner ring 48.36 % with the rest 9.94 %; all 48.36 %.
Radial power peaking in the fuel and trap-centre thermal flux, both at
fixed power (relative to the uniform 9.94 % case).
"""
from __future__ import annotations

import math

from common import (bz2, data, fuel, fuel_area, model, position_area,
                    refl_width, trap_radius_one_position, water)
from homayoun.report import Report


def solve_case(inner, outer):
    rt = trap_radius_one_position()
    a_in = data.reg("ch10.burned_ring_positions") * position_area()
    r1 = math.sqrt(rt ** 2 + a_in / math.pi)
    r2 = math.sqrt(rt ** 2 + fuel_area() / math.pi)
    regions = [(water(), rt), (inner, r1 - rt), (outer, r2 - r1),
               (water(), refl_width())]
    sol = model.fd_solve(regions, "cyl", 0.1, bz2(), "zero",
                         data.reg("ch10.tol_k"))
    q = sol.source()
    fuel_mask = (sol.region == 1) | (sol.region == 2)
    p = sol.total_source()
    peak = q[fuel_mask].max() / sol.average(q, fuel_mask)
    return sol.k, peak, sol.phi2[0] / p, sol.average(sol.phi2, fuel_mask) / p


# [start: solve]
def solve():
    lo, hi = fuel("bu10"), fuel("bu48")
    cases = [("all 9.94 %", lo, lo), ("ring 48.36 %, rest 9.94 %", hi, lo),
             ("all 48.36 %", hi, hi)]
    out = [(name, *solve_case(a, b)) for name, a, b in cases]
    ref = out[0][3]
    return [(n, k, pk, c / ref, f / ref) for n, k, pk, c, f in out]
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Trap of one position; inner ring = area of 6 positions")
    r.line("fluxes at fixed power, relative to the all-9.94 % trap centre")
    r.table(["loading", "k", "peaking", "trap centre", "fuel avg"],
            [list(x) for x in rows], ["s", ".5f", ".3f", ".3f", ".4f"])
    r.save("companion/ch10/expected/burned_ring.txt")


if __name__ == "__main__":
    main()
