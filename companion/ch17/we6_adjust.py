"""WE 17-6 (M): adjusting the slab parameters (and the fission-rate
nu-bar) with a synthetic foil measurement of the trap-to-fuel thermal
flux ratio (E2), for three
measurement cases: the lesson case, a precise one and an
inconsistent one; consistency by chi^2 and its effect on R_t.

Output: expected/we6_adjust.txt."""
from __future__ import annotations

import math

import numpy as np
from scipy import stats

import common as c
import model
from homayoun.report import Report
from lessons_g import sensitivities


# [start: solve]
def solve():
    C = c.covariance_ext()
    S, _, _ = sensitivities()
    ex = c.R("ch17.experiments")
    cases = [("lesson case   ", ex["E2_dev"], ex["E2_unc"]),
             ("precise foil", ex["E2_precise_dev"], ex["E2_precise_unc"]),
             ("inconsistent", ex["E2_bad_dev"], ex["E2_unc"])]
    out = []
    for name, d, u in cases:
        xp, Cp, chi2, K = model.gls_update(np.zeros(c.NP_EXT), C,
                                           S["E2"][None, :],
                                           np.array([[u * u]]), np.array([d]))
        p_val = float(stats.chi2.sf(chi2, 1))
        out.append([name, 100 * d, 100 * u, chi2, p_val,
                    100 * float(S["A2"] @ xp),
                    100 * math.sqrt(model.sandwich(S["A2"], Cp))])
    prior = 100 * math.sqrt(model.sandwich(S["A2"], C))
    ue2 = 100 * math.sqrt(model.sandwich(S["E2"], C))
    return out, prior, ue2
# [end: solve]


def main():
    out, prior, ue2 = solve()
    r = Report()
    r.kv("prior data-induced u of R_t (%)", prior, ".3f")
    r.kv("prior data-induced u of E2 (%)", ue2, ".3f")
    r.line("one experiment E2, three measurement cases:")
    r.table(["case", "d %", "u_E %", "chi2", "p-value", "dR_t %", "post u %"],
            out, ["s", "+.2f", ".2f", ".3f", ".4f", "+.3f", ".3f"])
    r.save("companion/ch17/expected/we6_adjust.txt")


if __name__ == "__main__":
    main()
