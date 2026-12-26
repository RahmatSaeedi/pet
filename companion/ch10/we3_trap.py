"""WE 10-3 (N): flux peaking in the central water trap.

Equivalent cylinder (A-181): water trap of one lattice position (equal-area
radius), fuel annulus of 25 standard elements, water reflector 24.3 cm,
axial leakage from H_ext = 76 cm. Thermal flux in the trap relative to the
fuel average, compared with ANL's published 2-D results (TECDOC-233 F-1,
Tables 10 and 11). Sensitivity: graphite faces (A-188). Absolute values
are anchored to ANL's core-average thermal flux (D-101).
"""
from __future__ import annotations

import math

from common import (data, fuel, graphite, height_ext, hrr_solve, model,
                    trap_radius_one_position, water, fuel_area, bz2)
from homayoun.report import Report, write_csv


def graphite_faces_solve(r_trap):
    """Reflector = graphite row (7.7 cm) then water (23.1 cm)."""
    g_t = float(data.reg("hrr.pitch").split("x")[0]) / 10.0
    w_t = data.reg("hrr.water_reflector_y_mm") / 10.0
    r_fuel = math.sqrt(r_trap ** 2 + fuel_area() / math.pi)
    regions = [(water(), r_trap), (fuel("bu0"), r_fuel - r_trap),
               (graphite(), g_t), (water(), w_t)]
    sol = model.fd_solve(regions, "cyl", 0.1, bz2(), "zero",
                         data.reg("ch10.tol_k"))
    return sol, model.trap_metrics(sol, 0, 1)


def graphite_perimeter_fraction():
    p_y, p_x = (float(v) / 10.0 for v in data.reg("hrr.pitch").split("x"))
    nx, ny = (int(v) for v in data.reg("hrr.grid").split("x"))
    # TECDOC-233 p. 445, Fig. 1: 81 mm along x (6 columns), 77 mm along y
    # (5 rows); graphite on the two faces normal to y, on the four middle
    # positions of each, with water at the corners
    len_x, len_y = nx * p_x, ny * p_y
    graph = data.reg("hrr_core_map.graphite_positions_per_face") * p_x
    return 2 * graph / (2 * len_x + 2 * len_y)


# [start: solve]
def solve():
    rt = trap_radius_one_position()
    sol, m = hrr_solve(rt)
    solg, mg = graphite_faces_solve(rt)
    fg = graphite_perimeter_fraction()
    bol = data.reg("hrr_anl.flux_leu_bol")
    eol = data.reg("hrr_anl.flux_leu_eol")
    axial = model.chopped_cosine_avg(data.reg("hrr.active_height") / 10.0,
                                     height_ext())
    out = dict(rt=rt, k=sol.k, k_g=solg.k, fg=fg,
               k_mix=(1 - fg) * sol.k + fg * solg.k,
               k_anl=data.reg("hrr_anl.keff_leu_fresh"),
               trap=m["phi2_trap"] / m["phi2_fuel"],
               centre=m["phi2_centre"] / m["phi2_fuel"],
               trap_g=mg["phi2_trap"] / mg["phi2_fuel"],
               centre_g=mg["phi2_centre"] / mg["phi2_fuel"],
               anl_trap_bol=bol[4] / bol[3], anl_trap_eol=eol[4] / eol[3],
               anl_centre_bol=bol[5] / bol[3],
               index_centre=m["phi1_centre"] / m["phi2_centre"],
               index_fuel=m["phi1_fuel"] / m["phi2_fuel"],
               peaking=m["peaking"], axial=axial, core_anl=bol[3],
               anl_mid=bol[6])
    out["trap_mix"] = (1 - fg) * out["trap"] + fg * out["trap_g"]
    out["centre_mix"] = (1 - fg) * out["centre"] + fg * out["centre_g"]
    out["abs_centre"] = out["centre"] * bol[3]
    out["abs_mid"] = out["abs_centre"] / axial
    return out, sol
# [end: solve]


def main():
    s, sol = solve()
    r = Report()
    r.line(f"Equivalent cylinder, trap radius {s['rt']:.3f} cm, fresh LEU")
    r.line()
    r.table(["quantity", "water refl.", "graphite faces", "mixed",
             "ANL"],
            [["k_eff", s["k"], s["k_g"], s["k_mix"], s["k_anl"]],
             ["trap avg / fuel avg (phi2)", s["trap"], s["trap_g"],
              s["trap_mix"], s["anl_trap_bol"]],
             ["centre / fuel avg (phi2)", s["centre"], s["centre_g"],
              s["centre_mix"], s["anl_centre_bol"]]],
            ["s", ".4f", ".4f", ".4f", ".4f"])
    r.line(f"mixed = perimeter weight {s['fg']:.3f} on graphite faces;"
           " ANL ratios: 20 % BOL")
    r.kv("ANL trap avg / core avg, 20 % EOL", s["anl_trap_eol"], ".4f")
    r.line()
    r.kv("spectral index phi1/phi2, centre", s["index_centre"], ".3f")
    r.kv("spectral index phi1/phi2, fuel", s["index_fuel"], ".3f")
    r.kv("radial power peaking in fuel", s["peaking"], ".3f")
    r.line()
    r.line("Absolute phi2 anchored to ANL BOL fuel-region average phi2")
    r.kv("ANL core average phi2", s["core_anl"], ".4e", "n/cm2/s")
    r.kv("model trap centre, axial avg", s["abs_centre"], ".4e", "n/cm2/s")
    r.kv("axial average / midplane", s["axial"], ".4f")
    r.kv("model (fresh) trap centre, midplane", s["abs_mid"], ".4e", "n/cm2/s")
    r.kv("ANL (BOL) trap centre, midplane", s["anl_mid"], ".4e", "n/cm2/s")
    r.save("companion/ch10/expected/we3_trap.txt")
    q = sol.source()
    fuel_mask = sol.region == 1
    p2f = sol.average(sol.phi2, fuel_mask)
    qf = sol.average(q, fuel_mask)
    rows = [[sol.x[i], sol.phi1[i] / p2f, sol.phi2[i] / p2f,
             q[i] / qf if fuel_mask[i] else 0.0]
            for i in range(0, len(sol.x), 2)]
    write_csv("diagrams/data/ch10-trap-flux.csv", ["r", "f1", "f2", "q"], rows)


if __name__ == "__main__":
    main()
