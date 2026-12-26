"""Lesson f-reactor-eq: k of bare U-235/graphite slabs (Lamarsh Example 6.8
composition, 2e-4 g U-235 per cm3) against thickness: non-leakage
probability, absorption and leakage shares, and the critical thickness."""
from __future__ import annotations

from common import lamarsh_example, lamarsh_u_graphite, model
from homayoun.report import Report

A_EXT = [200.0, 300.0, 400.0, 600.0, 1000.0, 2000.0]


# [start: solve]
def solve():
    c = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    rows = []
    for a in A_EXT:
        b2 = model.buckling("slab", a)
        k = model.k_one_group(c["nusf"], c["sa"], c["D"], b2)
        pnl = model.non_leakage(c["L2"], b2)
        rows.append((a, b2, pnl, 1 - pnl, k))
    bm2 = model.material_buckling(c["kinf"], c["L2"])
    a_crit = model.critical_size("slab", bm2)
    return c, rows, bm2, a_crit
# [end: solve]


def main():
    c, rows, bm2, a_crit = solve()
    r = Report()
    r.kv("Z = Sa_F/Sa_M", c["Z"], ".5f")
    r.kv("thermal utilization f", c["f"], ".4f")
    r.kv("k_inf = eta_T f", c["kinf"], ".4f")
    r.kv("L^2 = (1-f) L_M^2", c["L2"], ".0f", "cm2")
    r.line()
    r.table(["a_ext cm", "B2 1/cm2", "P_NL", "leak frac", "k"],
            [list(x) for x in rows], [".0f", ".3e", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("material buckling B_m^2", bm2, ".4e", "1/cm2")
    r.kv("critical extrapolated thickness", a_crit, ".1f", "cm")
    r.save("companion/ch07/expected/bare_k.txt")


if __name__ == "__main__":
    main()
