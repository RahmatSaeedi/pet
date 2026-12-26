"""Lesson 2/3: the physics of a scattered photon.  Klein-Nishina against
the evaluated (XCOM) incoherent cross section, and the sampler against the
analytic mean energy loss."""
import math

import numpy as np

import common as C
from common import m

R_E2_B = 0.0794079          # r_e^2 in barn (CODATA r_e = 2.8179403e-13 cm)


def mean_fraction_analytic(E, n=20000):
    """<E'/E> over the Klein-Nishina distribution by midpoint quadrature in cos."""
    mu = (np.arange(n) + 0.5) / n * 2.0 - 1.0
    a = E / m.ME_C2
    r = 1.0 / (1.0 + a * (1.0 - mu))
    f = 0.5 * r**2 * (r + 1.0 / r - (1.0 - mu**2))
    return float(np.sum(f * r) / np.sum(f))


def main():
    r = C.Report()
    r.line("Klein-Nishina per electron vs XCOM incoherent (hydrogen, per electron)")
    awh = 1.00794
    rows = []
    t = m._unique_rows(m._elem_table("H"))
    for E in (0.02, 0.05, 0.1, 0.5, 1.0, 2.0, 10.0):
        kn = float(m.kn_total_per_electron(E)) * R_E2_B
        xc = float(m._loglog(np.array([E]), t[:, 0], t[:, 2])[0]) * awh / m.NA * 1e24
        rows.append((E, kn, xc, xc / kn - 1.0))
    r.table(["E MeV", "KN b", "XCOM b", "XCOM/KN-1"], [list(x) for x in rows],
            [".3f", ".5f", ".5f", "+.2%"])
    r.line()
    r.line("Mean fraction of energy kept: quadrature vs sampled (1e6 draws)")
    rng = np.random.default_rng(12)
    rows = []
    for E in (0.2, 0.511, 1.0, 2.0, 6.0):
        c = m.kn_sample_cos(np.full(1000000, E), rng)
        a = E / m.ME_C2
        samp = float(np.mean(1.0 / (1.0 + a * (1.0 - c))))
        ana = mean_fraction_analytic(E)
        rows.append((E, ana, samp, samp / ana - 1.0))
    r.table(["E MeV", "analytic", "sampled", "diff"], [list(x) for x in rows],
            [".3f", ".5f", ".5f", "+.4%"])
    r.save("companion/ch33/expected/l_klein.txt")


if __name__ == "__main__":
    main()
