"""Chapter 9 lesson e: which resonance approximation fits which U-238
resonance? For the first resonances: practical width Gamma_p =
Gamma sqrt(sigma0 / (sigma_p + sigma_b)) against the largest energy loss in
one collision with U-238, (1 - alpha) E0, and with hydrogen (E0); and the
NR and WR integrals of each resonance in the LEU cell (sigma_b of the
equivalence model with a = 1, the value of the hand calculations)."""
from __future__ import annotations

from common import awr, meat_anl, model, reg, sigma_b_equivalence
from common import sigma_pot_u, tau_moderator, u238_table
from homayoun.report import Report


# [start: solve]
def solve():
    meat = meat_anl("leu")
    c = model.dancoff_slab(tau_moderator(meat))
    sb = sigma_b_equivalence(meat, c, 1.0)
    sp = sigma_pot_u()
    a8 = awr("U-238")
    alpha = ((a8 - 1) / (a8 + 1)) ** 2
    g = reg("ch09.res_grid")
    rows = []
    for e0, s0, gam, gg, xi_ in u238_table(reg("ch09.fuel_temp_K"))[:6]:
        gp = gam * (s0 / (sp + sb)) ** 0.5
        loss_u = (1 - alpha) * e0
        one = [(e0, s0, gam, gg, xi_)]
        i_nr = model.i_res_homogeneous(one, sb, sp, int(g[0]), g[1], "NR")
        i_wr = model.i_res_homogeneous(one, sb, sp, int(g[0]), g[1], "WR")
        rows.append((e0, gam * 1e3, gp, loss_u, gp / loss_u, i_nr, i_wr))
    return sb, alpha, rows
# [end: solve]


def main():
    sb, alpha, rows = solve()
    r = Report()
    r.kv("sigma_d of the LEU lattice (equivalence, a = 1)", sb, ".0f", "b")
    r.kv("alpha of U-238", alpha, ".5f")
    r.table(["E0 eV", "Gam meV", "Gam_p eV", "loss U eV", "ratio", "I NR",
             "I WR"], [list(x) for x in rows],
            [".3f", ".2f", ".3f", ".3f", ".2f", ".3f", ".3f"])
    r.save("companion/ch09/expected/nr_wr.txt")


if __name__ == "__main__":
    main()
