"""WE 9-1 (A): k_inf of the HRR LEU plate cell by the four-factor formula.
(a) fully homogenized cell: flat thermal flux, U-238 resonance absorption
of a homogeneous mixture; (b) heterogeneous cell: collision-probability
thermal flux and the slab-lattice resonance integral (exact collision
probabilities, NR in energy). Compared with
the published cell values of ANL (EPRI-CELL) and EIR (WIMS-D)."""
from __future__ import annotations

from common import cell_widths, four_factor, meat_anl, model, reg, sigma_p_regions
from common import sigma_pot_u, u238_table, xi_sigma_v, xs, epsilon_estimate
from common import FLUX_KEY, nu235, thermal_regions, xs3g
from homayoun.report import Report


def homogenized(meat):
    """Four factors with no heterogeneity at all (flat flux, the U-238
    atoms spread over the whole half cell)."""
    w = cell_widths()
    tr = thermal_regions(meat)
    f = model.f_flat(tr["sa_u"] * w[0], [(tr["sa"][0] - tr["sa_u"]) * w[0]]
                     + [tr["sa"][i] * w[i] for i in (1, 2, 3)])
    s = sigma_p_regions(meat)
    scat = (s["meat_other"] * w[0] + s["clad"] * w[1] + s["water"] * w[2]
            + s["extra"] * w[3])
    sb = scat / (meat["N8"] * w[0])          # per U-238 atom, whole cell
    g = reg("ch09.res_grid")
    i_hom = (model.i_res_homogeneous(u238_table(reg("ch09.fuel_temp_K")), sb,
                                     sigma_pot_u(), int(g[0]), g[1])
             + model.i_one_over_v(xs("U-238", "sigma_g"), 0.625))
    p = model.resonance_escape(meat["N8"] * w[0], i_hom, xi_sigma_v(meat))
    g3 = xs3g("leu")[2]
    eta = model.eta_mix(nu235(), meat["N5"], g3[1], g3[0], meat["N8"], g3[2])
    eps = epsilon_estimate("leu", meat, FLUX_KEY["leu"])
    return {"eta": eta, "f": f, "p": p, "eps": eps, "I": i_hom, "sb": sb,
            "k": model.k_four(eta, f, p, eps)}


# [start: solve]
def solve():
    meat = meat_anl("leu")
    hom = homogenized(meat)
    het = four_factor("leu", meat)
    k_anl = reg("hrr_xs2g.anl_kinf_leu_fresh")
    k_eir = reg("hrr_xs2g.fuel_leu_bu0")[7]
    return hom, het, k_anl, k_eir
# [end: solve]


def main():
    hom, het, k_anl, k_eir = solve()
    r = Report()
    r.table(["factor", "homogenized", "heterogeneous", "ratio"],
            [[n, hom[k], het[k], het[k] / hom[k]] for n, k in
             [("eta", "eta"), ("f", "f"), ("p", "p"), ("epsilon", "eps"),
              ("k_inf", "k")]],
            ["s", ".5f", ".5f", ".5f"])
    r.kv("I_eff, homogenized (NR, sigma_d)", hom["I"], ".2f", "b")
    r.kv("sigma_d of the homogenized cell", hom["sb"], ".0f", "b")
    r.kv("I_eff, heterogeneous (CP slab, NR)", het["I"], ".2f", "b")
    r.line()
    r.kv("k_inf ANL EPRI-CELL (published)", k_anl, ".5f")
    r.kv("k_inf EIR WIMS-D (published)", k_eir, ".5f")
    r.kv("heterogeneous - ANL", het["k"] - k_anl, "+.4f")
    r.kv("heterogeneous - EIR", het["k"] - k_eir, "+.4f")
    r.kv("homogenized - ANL", hom["k"] - k_anl, "+.4f")
    r.kv("ANL - EIR (two published codes)", k_anl - k_eir, "+.4f")
    meat = meat_anl("leu")
    dlnp = -meat["N8"] * cell_widths()[0] / xi_sigma_v(meat)
    r.kv("d ln p / d I_eff = Delta k/k per barn", dlnp, ".3e", "1/b")
    r.save("companion/ch09/expected/we1_kinf.txt")


if __name__ == "__main__":
    main()
