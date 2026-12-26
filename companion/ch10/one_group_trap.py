"""Lesson h: what one-group theory says about a water trap. The equivalent
cylinder with the benchmark trap solved (a) in two groups and (b) in one
group built from the thermal-group constants, with nu Sigma_f of the fuel
chosen so that the one-group k_inf equals the two-group k_inf. The
one-group trap has no source of its own: its flux can only fall.
"""
from __future__ import annotations

from common import (bz2, data, fuel, fuel_area, hrr_solve, model,
                    refl_width, trap_radius_one_position, water)
from homayoun.report import Report


def one_group(m, nsf=0.0, name=""):
    """Group 1 carries the one-group problem; group 2 is a decoupled dummy."""
    return model.Mat(name or m.name, m.D2, 1.0, m.Sa2, 1.0, 0.0, nsf, 0.0)


# [start: solve]
def solve():
    rt = trap_radius_one_position()
    f, w = fuel("bu0"), water()
    _, m2 = hrr_solve(rt)
    f1 = one_group(f, model.kinf(f) * f.Sa2, "1g fuel")
    w1 = one_group(w, 0.0, "1g water")
    regions = model.hrr_regions(f1, w1, w1, rt, fuel_area(), refl_width())
    sol = model.fd_solve(regions, "cyl", 0.1, bz2(), "zero",
                         data.reg("ch10.tol_k"))
    fuel_mask = sol.region == 1
    trap = sol.region == 0
    avg = sol.average(sol.phi1, fuel_mask)
    one = dict(k=sol.k, centre=sol.phi1[0] / avg,
               trap=sol.average(sol.phi1, trap) / avg)
    two = dict(k=m2["k"], centre=m2["phi2_centre"] / m2["phi2_fuel"],
               trap=m2["phi2_trap"] / m2["phi2_fuel"])
    return one, two
# [end: solve]


def main():
    one, two = solve()
    r = Report()
    r.line("Benchmark trap, equivalent cylinder: thermal (or one-group) flux")
    r.line("at the trap centre and over the trap, relative to the fuel average")
    r.table(["model", "k", "centre/fuel", "trap avg/fuel"],
            [["two-group", two["k"], two["centre"], two["trap"]],
             ["one-group (thermal)", one["k"], one["centre"], one["trap"]]],
            ["s", ".5f", ".3f", ".3f"])
    r.save("companion/ch10/expected/one_group_trap.txt")


if __name__ == "__main__":
    main()
