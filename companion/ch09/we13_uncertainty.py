"""WE 9-13 (M): nuclear-data uncertainty of the LEU cell k_inf. Relative
sensitivities from the sensitivity lesson (sensitivity.py) times the
published relative 1-sigma uncertainties of the inputs (IAEA standards
2017 for U-235 thermal constants and nu-bar; Atlas 2006 for U-238, H, Al;
Appendix C), combined as independent (no covariances). Compared with the
spread of the published cell codes (ANL, EIR) and of this chapter's model."""
from __future__ import annotations

import math

from common import nx, reg
from homayoun.report import Report
import sensitivity


def rel_unc():
    n = nx()["nuclides"]
    nu = nx()["fission"]["U-235"]["nu_bar_thermal"]
    return {
        "nu-bar U-235": nu["std2017_unc"] / nu["std2017"],
        "sigma_f U-235 (th)": n["U-235"]["sigma_f"]["std2017_unc"]
        / n["U-235"]["sigma_f"]["std2017"],
        "sigma_gamma U-235 (th)": n["U-235"]["sigma_g"]["std2017_unc"]
        / n["U-235"]["sigma_g"]["std2017"],
        "sigma_a U-238 (th)": n["U-238"]["sigma_g"]["atlas_unc"]
        / n["U-238"]["sigma_g"]["atlas"],
        "I_eff U-238": n["U-238"]["I_g"]["unc"] / n["U-238"]["I_g"]["value"],
        "Sigma_a water (th)": n["H-1"]["sigma_g"]["unc"]
        / n["H-1"]["sigma_g"]["value"],
        "Sigma_a Al (th)": n["Al-27"]["sigma_g"]["unc"]
        / n["Al-27"]["sigma_g"]["value"],
        "xi Sigma_p of the cell": n["H-1"]["sigma_s_free"]["unc"]
        / n["H-1"]["sigma_s_free"]["value"],
    }


# [start: solve]
def solve():
    k0, h, sens = sensitivity.solve()
    u = rel_unc()
    rows = [(name, s, u[name], s * u[name]) for name, s in sens]
    rows.sort(key=lambda x: -abs(x[3]))
    total = math.sqrt(sum(c * c for *_, c in rows))
    k_anl = reg("hrr_xs2g.anl_kinf_leu_fresh")
    k_eir = reg("hrr_xs2g.fuel_leu_bu0")[7]
    return k0, rows, total, (k_anl - k_eir) / k_anl, (k0 - k_anl) / k_anl
# [end: solve]


def main():
    k0, rows, total, d_codes, d_model = solve()
    r = Report()
    r.table(["input", "S", "rel. 1-sigma", "S x sigma"], [list(x) for x in rows],
            ["s", "+.4f", ".5f", "+.5f"])
    r.line()
    r.kv("k_inf (this chapter)", k0, ".5f")
    r.kv("relative 1-sigma of k_inf (data)", total, ".5f")
    r.kv("  in mk", total * 1e3, ".2f", "mk")
    r.kv("(ANL - EIR) / ANL", d_codes, "+.5f")
    r.kv("(this chapter - ANL) / ANL", d_model, "+.5f")
    r.save("companion/ch09/expected/we13_uncertainty.txt")


if __name__ == "__main__":
    main()
