"""Lesson 12-c: beta of a fuel mixture (U-235 + U-238 fast fission).

beta of U-235 (thermal) and U-238 (2 MeV) from ENDF/B-VIII.0, nu_d / nu.
A fission-weighted mixture with a U-238 share F8 (teaching sweep, A-223):
beta = sum F_k beta_k and lambda_i weighted by precursor production.
For comparison: the ANL LEU and HEU family data of the benchmark core.
"""
from __future__ import annotations

from common import beta_nuclide, data, endf8, hrr, hrr_heu, model, nu_d, nu_total
from homayoun.report import Report


# [start: solve]
def solve():
    k5, k8 = endf8("U-235"), endf8("U-238")
    rows = []
    for f8 in data.reg("ch12.u238_fission_share"):
        mix = model.mixture("mix", [(k5, 1.0 - f8), (k8, f8)], k5.Lam)
        rows.append((f8, mix.beta, mix.l[0], mix.l[2], mix.l[4],
                     model.mean_delay(mix)))
    return k5, k8, rows, hrr(), hrr_heu()
# [end: solve]


def main():
    k5, k8, rows, leu, heu = solve()
    r = Report()
    r.line("Physical delayed fractions, ENDF/B-VIII.0 (nu_d / nu)")
    r.table(["nuclide", "energy", "nu_d", "nu", "beta"],
            [["U-235", "thermal", nu_d("U-235", 1e-5), nu_total("U-235"),
              beta_nuclide("U-235")],
             ["U-238", "2 MeV", nu_d("U-238", 2e6), nu_total("U-238"),
              beta_nuclide("U-238")]],
            ["s", "s", ".5f", ".4f", ".5f"])
    r.kv("beta(U-238) / beta(U-235)", k8.beta / k5.beta, ".3f")
    r.line()
    r.line("Fission-weighted mixture with U-238 share F8")
    r.table(["F8", "beta", "lam1", "lam3", "lam5", "mean delay s"], rows,
            [".4f", ".6f", ".5f", ".5f", ".5f", ".3f"])
    r.line()
    r.line("ANL effective family data of the benchmark core (TECDOC-643)")
    r.table(["core", "beta_eff", "lam3", "lam4", "lam6", "Lambda us"],
            [["LEU", leu.beta, leu.l[2], leu.l[3], leu.l[5], leu.Lam * 1e6],
             ["HEU", heu.beta, heu.l[2], heu.l[3], heu.l[5], heu.Lam * 1e6]],
            ["s", ".6f", ".4f", ".4f", ".4f", ".2f"])
    r.save("companion/ch12/expected/l_beta_mix.txt")


if __name__ == "__main__":
    main()
