"""Lesson 1 (narrow beam) and lesson 2 (why scatter matters): attenuation
coefficients of the chapter's media from NIST XCOM element data, the mixture
rule against NIST's own compound tables, half- and tenth-value layers, and the
share of interactions that scatter instead of absorbing."""
import math

import numpy as np

import common as C
from common import m

ENERGIES = [0.511, 1.0, 2.0]
MEDIA = ["water", "concrete", "iron", "lead"]


# [start: solve]
def coefficients():
    """mu/rho (cm2/g), mu (1/cm), HVL and TVL (cm) per medium and energy."""
    rows = []
    for name in MEDIA:
        med = m.make_medium(name)
        for E in ENERGIES:
            mu = float(med.mu(E))
            rows.append((name, E, mu / med.rho, mu, math.log(2) / mu,
                         math.log(10) / mu, float(med.mu(E, "incoh")) / mu))
    return rows
# [end: solve]


def mixture_check():
    """XCOM element sum (with coherent) against the NIST compound table."""
    out = []
    for key in ("water", "concrete"):
        med = m.make_medium(key)
        t = m.nist_table(key)
        for E in ENERGIES:
            ours = float(med.mu_rho(E, "total_with_coh"))
            nist = float(np.exp(np.interp(math.log(E), np.log(t[:, 0]), np.log(t[:, 1]))))
            out.append((key, E, ours, nist, ours / nist - 1.0))
    return out


def main():
    r = C.Report()
    r.line("Attenuation of narrow beams, no coherent scattering in mu")
    r.table(["medium", "E MeV", "mu/rho", "mu 1/cm", "HVL cm", "TVL cm", "scatter"],
            [list(x) for x in coefficients()],
            ["s", ".3f", ".5f", ".5f", ".3f", ".2f", ".3f"])
    r.line()
    r.line("Mixture rule: XCOM element sum vs NIST compound table (with coh.)")
    r.table(["medium", "E MeV", "ours", "NIST", "diff"],
            [list(x) for x in mixture_check()], ["s", ".3f", ".5f", ".5f", "+.2%"])
    r.line()
    r.line("Lead: share of mu by process at 1 MeV (incoh, photo, pair)")
    pb = m.make_medium("lead")
    tot = float(pb.mu(1.0))
    r.line("  " + "  ".join(f"{k} {float(pb.mu(1.0, k)) / tot:.4f}" for k in ("incoh", "pe", "pair")))
    r.save("companion/ch33/expected/l_narrow.txt")


if __name__ == "__main__":
    main()
