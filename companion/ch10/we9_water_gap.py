"""WE 10-9 (N): a water gap in a fuel lattice; thermal flux peaking and
the power peak in the fuel next to the water.

Slab lattice of fresh LEU fuel, half-width 40 cm, reflective outer
boundary (an "infinite" lattice, A-184), transverse leakage from the HRR
height. A water gap of width w at the centre. For each width: k, the
reactivity relative to no gap, the thermal flux at the gap centre and the
power density in the first fuel cell next to the gap, both relative to the
fuel 20 cm from the gap face (local reference, A-184) and to the fuel at
the reflective boundary (the far field of this periodic array of gaps).
"""
from __future__ import annotations

from common import bz2, data, fuel, model, water
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    f, w = fuel("bu0"), water()
    half = data.reg("ch10.lattice_halfwidth_cm")
    dref = data.reg("ch10.gap_ref_distance_cm")
    rows = []
    k0 = None
    for gap in data.reg("ch10.gap_width_cm"):
        regions = ([(w, gap / 2)] if gap > 0 else []) + [(f, half)]
        sol = model.fd_solve(regions, "slab", 0.05, bz2(), "reflective",
                             data.reg("ch10.tol_k"))
        k0 = k0 or sol.k
        q = sol.source()
        fuel_i = 1 if gap > 0 else 0
        idx = [i for i in range(len(sol.x)) if sol.region[i] == fuel_i]
        j = next(i for i in idx if sol.x[i] - gap / 2 >= dref)
        rows.append((gap, sol.k, 1e5 * model.reactivity(sol.k, k0),
                     sol.phi2[0] / sol.phi2[j], q[idx[0]] / q[j],
                     q[idx[0]] / q[idx[-1]]))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Water gap of width w in an infinite fresh-LEU slab lattice")
    r.line("gap centre and first fuel cell against fuel 20 cm from the gap")
    r.line("face (local) and against the fuel at the boundary (far)")
    r.table(["w cm", "k", "rho pcm", "phi2 gap/loc", "power edge/loc",
             "edge/far"],
            [list(x) for x in rows],
            [".1f", ".5f", "+.0f", ".3f", ".3f", ".3f"])
    r.save("companion/ch10/expected/we9_water_gap.txt")
    write_csv("diagrams/data/ch10-water-gap.csv", ["w", "flux", "power"],
              [[x[0], x[3], x[4]] for x in rows])


if __name__ == "__main__":
    main()
