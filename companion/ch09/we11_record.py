"""WE 9-11 (G): validation matrix of the Chapter 9 lattice model -- every
quantity the chapter computes for the HRR cell beside the published value
it can be compared with -- the input to the lattice-data decision record
(D-090, D-091) and its open items."""
from __future__ import annotations

import math

from common import i_eff_exact, meat_anl, model, p_resonance, reg, tau_moderator
from common import anl_water_thermal, thick_water, water_sa_2200, xs3g
from homayoun.report import Report
import six_factor
import we1_kinf
import we7_inventory
import we8_homog


# [start: solve]
def solve():
    rows = []
    hom, het, k_anl, k_eir = we1_kinf.solve()
    rows.append(("k_inf LEU cell", het["k"], k_anl, "ANL F-1 T8"))
    meat = meat_anl("leu")
    c = model.dancoff_slab(tau_moderator(meat))
    c_pub = reg("hrr_lattice.dancoff_anl")
    rows.append(("Dancoff factor", c, c_pub, "ANL F-1"))
    i20 = het["I"]
    du = math.log(5530.0 / 0.625)
    i_anl = xs3g("leu")[1][2] * du
    rows.append(("I_eff U-238 LEU, b", i20, i_anl, "ANL F-1 T7"))
    i50 = i_eff_exact(meat, 50 + 273.15)
    i38 = i_eff_exact(meat, 38 + 273.15)
    slope = math.log(p_resonance(meat, i50) / p_resonance(meat, i38)) / 12.0
    kl = dict(reg("hrr_lattice.fuel_temp_leu"))
    rows.append(("Doppler d ln k/dT, 1/C", slope, math.log(kl[50] / kl[38]) / 12.0,
                 "ANL G-1 T6"))
    sf = six_factor.solve()
    k2 = sf["d"]["k"]
    rows.append(("k_eff bare 2-group", k2, sf["k_anl"], "ANL F-1 T10"))
    nu, inv = we7_inventory.solve()
    res, _, eir = we8_homog.solve()
    rows.append(("Sigma_a2 of the cell, 1/cm", res["CP flux"]["sa"], eir["Sa2"], "EIR F-3"))
    rows.append(("D2 of the cell, cm", res["CP flux"]["d_tr"], eir["D2"], "EIR F-3"))
    rows.append(("Sigma_a of thick water", water_sa_2200() * thick_water()["inv_v"],
                 anl_water_thermal()[1], "ANL F-1 T7"))
    rows.append(("k from LEU inventory", inv["leu"]["k"], inv["leu"]["k_anl"],
                 "ANL F-1 T12"))
    return [(n, a, b, a / b - 1.0, s) for n, a, b, s in rows]
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.table(["quantity", "this chapter", "published", "rel. diff", "source"],
            [list(x) for x in rows], ["s", ".5g", ".5g", "+.4f", "s"])
    r.line()
    worst = max(rows, key=lambda x: abs(x[3]))
    r.kv("largest relative difference", worst[3], "+.4f")
    r.kv("  in", worst[0], "")
    r.save("companion/ch09/expected/we11_record.txt")


if __name__ == "__main__":
    main()
