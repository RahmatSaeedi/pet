"""Lesson e: the equivalent cylinder with the benchmark trap for each
burnup row of the EIR table (uniform burnup, fresh water). k, the excess
reactivity in dollars, and the trap-centre thermal flux relative to the
fuel average, against ANL's published BOL and EOL keff (mixed burnup, with
xenon). A trend for Chapter 14, not a cycle calculation.
"""
from __future__ import annotations

from common import BURNUPS, data, fuel, hrr_solve, trap_radius_one_position
from homayoun.report import Report


# [start: solve]
def solve():
    rt = trap_radius_one_position()
    beta = data.reg("hrr.beta_eff")
    rows = []
    for bu, key in zip(data.reg("hrr_xs2g.burnups_pct"), BURNUPS):
        _, m = hrr_solve(rt, fuel_mat=fuel(key))
        rho = (m["k"] - 1.0) / m["k"]
        rows.append((bu, m["k"], rho / beta,
                     m["phi2_centre"] / m["phi2_fuel"], m["peaking"]))
    anl = (data.reg("hrr_anl.keff_leu_bol"), data.reg("hrr_anl.keff_leu_eol"))
    return rows, anl
# [end: solve]


def main():
    rows, anl = solve()
    r = Report()
    r.line("Equivalent cylinder with the benchmark trap, uniform burnup")
    r.table(["burnup %", "k", "excess $", "centre/fuel", "peaking"],
            [list(x) for x in rows], [".2f", ".5f", "+.2f", ".3f", ".3f"])
    r.line()
    r.kv("ANL keff BOL (mixed burnup, Xe)", anl[0], ".5f")
    r.kv("ANL keff EOL (mixed burnup, Xe)", anl[1], ".5f")
    r.save("companion/ch10/expected/burnup_k.txt")


if __name__ == "__main__":
    main()
