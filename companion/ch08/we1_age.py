"""WE 8-1 (A): Fermi age and migration length of H2O, D2O, Be and graphite;
what they mean for the choice of reflector.

tau: age theory from the U-235 fission spectrum to the cut-off 0.625 eV with
ENDF/B-VIII.0 cross sections (this chapter) and the published "age to
thermal" of Lamarsh Table 5.3 (Ch 7 data). L^2, D: Lamarsh Table 5.2.
M^2 = L^2 + tau. Reflector reading: one-group diffusion albedo of a slab of
thickness a and the thickness at which it reaches 95 % of its saturated
value; sqrt(tau) as the length scale of fast-neutron return.
"""
from __future__ import annotations

import math

from scipy.optimize import brentq

from homayoun.chapters import load

from common import MASS_RATIO, age_table, data, lamarsh, mean_age, moderator, model, xs_func
from homayoun.report import Report

MODS = ["H2O", "D2O", "Be", "graphite"]


CH7 = load(7, "model")   # Chapter 7 albedo (D-902: one model)


# [start: solve]
def solve():
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    thick = data.reg("slowing08.reflector_thickness_cm")
    rows, refl = [], []
    for m in MODS:
        comp = moderator(m)["nuclides"]
        s = [N * float(xs_func(n)(1.0)) for n, N in comp]
        xb = model.xi_mixture(s, [model.xi(MASS_RATIO[n]) for n, _ in comp])
        tau_th = mean_age(comp, Ec, table=age_table(comp))
        tau_l = float(lamarsh("fast_group", m)["tau_cm2"])
        th = lamarsh("moderators_20C", m)
        L2, D, L = float(th["L2_cm2"]), float(th["D_cm"]), float(th["L_cm"])
        M2 = model.migration_area(L2, tau_l)
        rows.append((m, xb, tau_th, tau_l, L2, M2, math.sqrt(M2),
                     math.sqrt(tau_l)))
        b_inf = CH7.albedo_slab(D, L)
        a95 = brentq(lambda a: CH7.albedo_physical(D, L, a) - 0.95 * b_inf,
                     1e-3, 50 * L)
        alb = [CH7.albedo_physical(D, L, a) for a in thick]
        refl.append((m, b_inf, a95, alb))
    return Ec, thick, rows, refl
# [end: solve]


def main():
    Ec, thick, rows, refl = solve()
    r = Report()
    r.line(f"Fermi age to {Ec:g} eV (age theory, this chapter) and to thermal")
    r.line("(Lamarsh Table 5.3); L^2 Lamarsh Table 5.2; lengths in cm")
    r.line()
    r.table(["moderator", "xi-bar", "tau AT", "tau L", "L^2", "M^2", "M", "sqrt(tau)"],
            [list(x) for x in rows], ["s", ".3f", ".1f", ".0f", ".4g", ".4g", ".1f", ".1f"])
    r.line()
    r.line("Thermal albedo of a slab of physical thickness w, vacuum behind")
    r.line("(one-group diffusion, Chapter 7 albedo_physical)")
    r.table(["mod.", "R(inf)", "w95"] + [f"w={a:g}" for a in thick],
            [[m[:5], b, a] + list(v) for m, b, a, v in refl],
            ["s", ".3f", ".1f"] + [".3f"] * len(thick))
    r.save("companion/ch08/expected/we1_age.txt")


if __name__ == "__main__":
    main()
