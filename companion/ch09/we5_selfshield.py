"""WE 9-5 (N): effective resonance integral of U-238 in the HRR HEU, MEU and
LEU lattices. (1) slab lattice with exact collision probabilities, NR in
energy (fuel-to-fuel collision probability at every energy); (2)
equivalence theory with the Dancoff factor and a Bell factor; (3) the
value implied by the ANL group-2 cross section, sigma_g2 x ln(5.53 keV /
0.625 eV), which equals I_eff only if the group flux per unit lethargy is
the undepressed 1/E value; the flux deficit of the depressed resonances
gives the size of that bias; (4) for the LEU cell the same quantity from a
second laboratory of the benchmark (JAERI) and from the Monte Carlo tallies of
montecarlo.py. Fuel at 20 C (A-165); resonances below 1 keV."""
from __future__ import annotations

import math

from scipy.optimize import brentq

import montecarlo as mc
from common import FUELS, LABEL, i_eff_exact, meat_anl, model, reg, sigma_b_equivalence
from common import bell_fit, sigma_pot_u, tau_moderator, u238_table, xs, xs3g
from homayoun.report import Report, write_csv


def i_equiv(meat, t_k, bell):
    c = model.dancoff_slab(tau_moderator(meat))
    sb = sigma_b_equivalence(meat, c, bell)
    g = reg("ch09.res_grid")
    i = model.i_res_homogeneous(u238_table(t_k), sb, sigma_pot_u(), int(g[0]), g[1])
    return sb, i + model.i_one_over_v(xs("U-238", "sigma_g"), 0.625)


def flux_deficit(meat, t_k):
    """Lethargy 'missing' from the group flux, int (1 - phi/phi_1/E) du,
    NR fuel flux of the fitted equivalence model."""
    c = model.dancoff_slab(tau_moderator(meat))
    sb = sigma_b_equivalence(meat, c, bell_fit())
    g = reg("ch09.res_grid")
    x = model.x_grid(int(g[0]), g[1])
    sp = sigma_pot_u()
    tot = 0.0
    for e0, s0, gam, gg, xi_ in u238_table(t_k):
        st = s0 * model.psi(x, xi_)
        tot += float(model.np.trapezoid(st / (st + sp + sb), x)) * gam / (2 * e0)
    return tot


# [start: solve]
def solve():
    t_k = reg("ch09.fuel_temp_K")
    b5 = reg("hrr_lattice.group5_bounds_eV")
    du = math.log(b5[2] / b5[4])               # lethargy width of group 2
    rows = []
    for fu in FUELS:
        meat = meat_anl(fu)
        ex = i_eff_exact(meat, t_k)
        sb, eq1 = i_equiv(meat, t_k, 1.0)
        anl = xs3g(fu)[1][2] * du
        rows.append((fu, sb, ex, eq1, anl))
    leu = meat_anl("leu")
    ex_leu = rows[-1][2]
    a_fit = brentq(lambda a: i_equiv(leu, t_k, a)[1] - ex_leu, 0.5, 3.0)
    bells = [(a, i_equiv(leu, t_k, a)[1]) for a in reg("ch09.bell_factors")]
    deficit = flux_deficit(leu, t_k)
    return t_k, du, rows, a_fit, bells, deficit
# [end: solve]


def main():
    t_k, du, rows, a_fit, bells, deficit = solve()
    r = Report()
    r.kv("lethargy width of ANL group 2", du, ".4f")
    r.line()
    r.line("Effective resonance integral of U-238 (b), 0.625 eV - 1 keV")
    r.table(["fuel", "sigma_d b", "CP slab NR", "equiv a=1", "ANL g2"],
            [[LABEL[f], sb, ex, eq, anl] for f, sb, ex, eq, anl in rows],
            ["s", ".0f", ".2f", ".2f", ".2f"])
    r.line()
    heu = rows[0][2]
    r.line("Self-shielding relative to HEU (CP slab NR vs ANL group 2)")
    r.table(["fuel", "CP slab", "ANL"],
            [[LABEL[f], ex / heu, anl / rows[0][4]] for f, sb, ex, eq, anl in rows],
            ["s", ".4f", ".4f"])
    r.line()
    r.kv("Bell factor that matches CP slab NR (LEU)", a_fit, ".3f")
    for a, i in bells:
        r.kv(f"LEU equivalence with a = {a:g}", i, ".2f", "b")
    r.line()
    r.kv("LEU: flux deficit in group 2 (lethargy)", deficit, ".4f")
    r.kv("  mean flux / (1/E flux) in group 2", 1 - deficit / du, ".4f")
    r.kv("  sigma_g2 du / I_eff from this deficit", 1 / (1 - deficit / du), ".4f")
    r.line()
    t = mc.cell_leu()["t"][("meat", 2)]
    i_mc = (t["c8"] + t["f8"]) / t["flux"] / meat_anl("leu")["N8"] * du
    ours, anl = rows[-1][2], rows[-1][4]
    jaeri = float(reg("hrr_lattice.sigma_a8_epi_jaeri_leu")) * du
    r.line("LEU cell: sigma_a8 of group 2 times the lethargy width, b")
    r.table(["source", "b", "ours / it - 1, %"],
            [["ANL", anl, 100 * (ours / anl - 1)], ["JAERI", jaeri, 100 * (ours / jaeri - 1)],
             ["Monte Carlo", i_mc, 100 * (ours / i_mc - 1)]], ["s", ".1f", "+.1f"])
    r.kv("Monte Carlo / ours - 1", 100 * (i_mc / ours - 1), "+.1f", "%")
    r.save("companion/ch09/expected/we5_selfshield.txt")
    write_csv("diagrams/data/ch09-resint-marks.csv", ["sb", "exact", "anl"],
              [[sb, ex, anl] for f, sb, ex, eq, anl in rows])


if __name__ == "__main__":
    main()
