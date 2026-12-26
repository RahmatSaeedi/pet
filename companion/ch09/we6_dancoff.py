"""WE 9-6 (A): Dancoff factor of the HRR plate lattice, compared with the
value ANL put into EPRI-CELL (C = 0.5349, TECDOC-233 F-1). Black-slab
array: C = 2 E3(T_m), T_m = optical thickness (potential scattering)
between two meats. Two geometries: the ANL one-dimensional cell (clad,
water and the XTRA region) and the physical gap between plates."""
from __future__ import annotations

from scipy.optimize import brentq

from common import cell_widths, meat_anl, model, reg, sigma_b_equivalence
from common import sigma_p_regions, tau_moderator
from homayoun.report import Report


# [start: solve]
def solve():
    meat = meat_anl("leu")
    s = sigma_p_regions(meat)
    c_anl = reg("hrr_lattice.dancoff_anl")
    t_anl = tau_moderator(meat, with_extra=True)
    t_gap = tau_moderator(meat, with_extra=False)
    c1, c2 = model.dancoff_slab(t_anl), model.dancoff_slab(t_gap)
    # optical thickness that reproduces the ANL value exactly
    t_star = brentq(lambda t: model.dancoff_slab(t) - c_anl, 1e-3, 5.0)
    # sensitivity: water density -10 %
    c_low = model.dancoff_slab(tau_moderator(meat, 0.9, True))
    lbar = 2 * 2 * cell_widths()[0]
    sb_cell = sigma_b_equivalence(meat, c1, 1.0)
    sb_gap = sigma_b_equivalence(meat, c2, 1.0)
    return {"sb_cell": sb_cell, "sb_gap": sb_gap, "s": s, "t_anl": t_anl, "t_gap": t_gap, "c_anl_geo": c1,
            "c_gap": c2, "c_pub": c_anl, "t_star": t_star, "c_low": c_low,
            "lbar": lbar}
# [end: solve]


def main():
    v = solve()
    r = Report()
    r.line("Potential scattering of the regions (1/cm)")
    for k, x in v["s"].items():
        r.kv(f"  {k}", x, ".4f")
    r.line()
    r.kv("T_m, ANL cell (clad+water+XTRA)", v["t_anl"], ".4f")
    r.kv("C = 2 E3(T_m), ANL cell", v["c_anl_geo"], ".4f")
    r.kv("C published by ANL", v["c_pub"], ".4f")
    r.kv("T_m that gives the ANL value", v["t_star"], ".4f")
    r.kv("relative difference in C", v["c_anl_geo"] / v["c_pub"] - 1, ".2e")
    r.line()
    r.kv("T_m, plate gap only (clad+water)", v["t_gap"], ".4f")
    r.kv("C, plate gap only", v["c_gap"], ".4f")
    r.kv("sigma_d (a = 1), ANL cell", v["sb_cell"], ".1f", "b")
    r.kv("sigma_d (a = 1), plate gap only", v["sb_gap"], ".1f", "b")
    r.kv("  relative change", v["sb_gap"] / v["sb_cell"] - 1, "+.4f")
    r.kv("C, ANL cell, water density -10 %", v["c_low"], ".4f")
    r.kv("mean chord of the meat slab 2t", v["lbar"], ".3f", "cm")
    r.save("companion/ch09/expected/we6_dancoff.txt")


if __name__ == "__main__":
    main()
