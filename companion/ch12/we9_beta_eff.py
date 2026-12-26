"""WE 12-9 (A): why the HRR dollar is 727.5 pcm - an estimate of beta_eff.

beta_eff ~ beta_mix x gamma, where beta_mix is the fission-weighted
U-235/U-238 delayed fraction (ENDF/B-VIII.0, U-238 share 0.0053 from Ch 9, A-223) and
gamma = P_d / P_p the ratio of fast non-leakage probabilities of delayed
and prompt neutrons from the age model of lesson 12-c (A-224). Compared
with the ANL value. Sensitivity to the buckling and the U-238 share.
"""
from __future__ import annotations

from common import beta_eff, data, endf8, model
from l_beta_eff import averages, cell_age_table
from homayoun.report import Report


def gamma(Etab, Gtab, B2, Ec, a):
    _, P_p, groups = averages(Etab, Gtab, B2, Ec)
    return sum(ai * g[1] for ai, g in zip(a, groups)) / P_p


# [start: solve]
def solve():
    _, (Etab, Gtab) = cell_age_table()
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    B2 = float(data.reg("hrr.anl_buckling_cm2"))
    k5, k8 = endf8("U-235"), endf8("U-238")
    a = k5.b / k5.beta
    f8 = data.reg("ch12.u238_share_base")
    b_mix = model.mixture("m", [(k5, 1 - f8), (k8, f8)], k5.Lam).beta
    g = gamma(Etab, Gtab, B2, Ec, a)
    sweep_B = [(b2, gamma(Etab, Gtab, b2, Ec, a))
               for b2 in data.reg("ch12.buckling_sweep")]
    sweep_F = [(f, model.mixture("m", [(k5, 1 - f), (k8, f)], k5.Lam).beta * g)
               for f in data.reg("ch12.u238_fission_share")]
    return k5.beta, b_mix, g, b_mix * g, beta_eff(), sweep_B, sweep_F
# [end: solve]


def main():
    b5, bm, g, est, anl, sB, sF = solve()
    r = Report()
    r.kv("beta, U-235 thermal (B-VIII.0)", b5, ".6f")
    r.kv("beta_mix, U-238 share 0.0053 (Ch 9)", bm, ".6f")
    r.kv("gamma = P_d / P_p (age model)", g, ".4f")
    r.kv("estimate beta_mix x gamma", est, ".6f")
    r.kv("ANL beta_eff (TECDOC-643)", anl, ".6f")
    r.kv("estimate / ANL", est / anl, ".4f")
    r.kv("ANL / beta(U-235)", anl / b5, ".4f")
    r.line()
    r.table(["B^2 1/cm^2", "gamma"], sB, [".4g", ".4f"])
    r.line()
    r.table(["U-238 share", "beta_eff estimate"], sF, [".4f", ".6f"])
    r.save("companion/ch12/expected/we9_beta_eff.txt")


if __name__ == "__main__":
    main()
