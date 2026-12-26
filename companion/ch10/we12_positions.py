"""WE 10-12 (G): irradiation positions of the equivalent HRR cylinder, the
chapter's hand-over to Chapters 25 and 26.

For the benchmark trap and both reflector models (water all round; graphite
row then water, A-188): fast and thermal flux at the trap centre, averaged
over the trap, at the inner and outer fuel edges, averaged over the fuel,
and at the thermal maximum in the reflector. Relative values at fixed
power, absolute values anchored to ANL's core-average thermal flux
(axial averages, D-101) and the midplane value with the chopped cosine.
"""
from __future__ import annotations

import numpy as np

from common import data, height_ext, hrr_solve, model, trap_radius_one_position
from we3_trap import graphite_faces_solve
from homayoun.report import Report, write_csv


def positions(sol, m):
    p2f = m["phi2_fuel"] * sol.total_source()
    fuel = np.where(sol.region == 1)[0]
    i_in, i_out = fuel[0], fuel[-1]
    r_out = sol.edges[i_out + 1]
    xr, yr = model.peak_position(sol.x, sol.phi2, r_out)
    i_pk = int(np.argmin(abs(sol.x - xr)))
    trap = sol.region == 0
    vals = [("trap centre", sol.phi1[0], sol.phi2[0], 0.0),
            ("trap average", sol.average(sol.phi1, trap),
             sol.average(sol.phi2, trap), float("nan")),
            ("fuel, inner edge", sol.phi1[i_in], sol.phi2[i_in], sol.x[i_in]),
            ("fuel average", sol.average(sol.phi1, sol.region == 1),
             sol.average(sol.phi2, sol.region == 1), float("nan")),
            ("fuel, outer edge", sol.phi1[i_out], sol.phi2[i_out], sol.x[i_out]),
            ("reflector th. peak", sol.phi1[i_pk], yr, xr)]
    return [(n, a / p2f, b / p2f, x) for n, a, b, x in vals]


# [start: solve]
def solve():
    rt = trap_radius_one_position()
    sol_w, m_w = hrr_solve(rt)
    sol_g, m_g = graphite_faces_solve(rt)
    anchor = data.reg("hrr_anl.flux_leu_bol")[3]
    axial = model.chopped_cosine_avg(data.reg("hrr.active_height") / 10.0,
                                     height_ext())
    return (positions(sol_w, m_w), positions(sol_g, m_g), anchor, axial)
# [end: solve]


def main():
    pw, pg, anchor, axial = solve()
    r = Report()
    r.line("Fluxes relative to the fuel-average thermal flux (fixed power)")
    for title, rows in (("water reflector", pw), ("graphite row + water", pg)):
        r.line()
        r.line(f"{title}:")
        r.table(["position", "r cm", "phi1", "phi2", "phi1/phi2"],
                [[n, "-" if np.isnan(x) else f"{x:.2f}", a, b, a / b]
                 for n, a, b, x in rows],
                ["s", "s", ".3f", ".3f", ".3f"])
    r.line()
    r.line(f"Anchor: ANL BOL fuel-region average phi2 {anchor:.4e} n/cm2/s;")
    r.line("model ratios for fresh fuel (state effect: lesson i-limits)")
    r.line(f"axial average = {axial:.4f} x midplane")
    r.table(["position (water refl.)", "phi2 axial avg", "phi2 midplane"],
            [[n, f"{b * anchor:.3e}", f"{b * anchor / axial:.3e}"]
             for n, a, b, x in pw],
            ["s", "s", "s"])
    r.save("companion/ch10/expected/we12_positions.txt")
    write_csv("diagrams/data/ch10-positions.csv", ["i", "fast", "th"],
              [[i + 1, a, b] for i, (n, a, b, x) in enumerate(pw)])


if __name__ == "__main__":
    main()
