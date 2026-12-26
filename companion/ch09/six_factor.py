"""Chapter 9 lesson g: from k_inf to k_eff -- the six-factor formula for the
bare-equivalent HRR core. Two-group cell constants of EIR (TECDOC-233
F-3, LEU fresh) and the ANL buckling (F-1); compared with the published
ANL k_eff of the fresh LEU core (F-1 Table 10) and the Monte Carlo value
(Table 15)."""
from __future__ import annotations

import math

from common import leakage, reg
from homayoun.report import Report


# [start: solve]
def solve():
    lk = leakage(1.0)
    d = lk["two_group"]
    b2 = lk["B2"]
    k_one = d["kinf"] / (1.0 + d["M2"] * b2)         # one-group (migration)
    k_exp = d["kinf"] * math.exp(-d["tau"] * b2) / (1.0 + d["L2"] * b2)
    return {"d": d, "b2": b2, "k_one": k_one, "k_exp": k_exp,
            "k_anl": reg("hrr_anl.keff_leu_fresh"),
            "k_mc": reg("hrr_lattice.keff_mc_fresh")}
# [end: solve]


def main():
    v = solve()
    d = v["d"]
    r = Report()
    r.kv("ANL buckling B^2", v["b2"], ".5e", "1/cm2")
    r.kv("Fermi age tau = D1/(Sa1+S12)", d["tau"], ".2f", "cm2")
    r.kv("thermal diffusion area L^2", d["L2"], ".3f", "cm2")
    r.kv("migration area M^2", d["M2"], ".2f", "cm2")
    r.kv("k_inf (two-group, EIR)", d["kinf"], ".5f")
    r.kv("fast non-leakage P_FNL", d["P_FNL"], ".4f")
    r.kv("thermal non-leakage P_TNL", d["P_TNL"], ".4f")
    r.kv("k_eff two-group bare", d["k"], ".5f")
    r.kv("k_eff = k_inf/(1 + M^2 B^2)", v["k_one"], ".5f")
    r.kv("k_eff with exp(-tau B^2) (age)", v["k_exp"], ".5f")
    r.line()
    r.kv("ANL k_eff fresh LEU core (diffusion)", v["k_anl"], ".5f")
    r.kv("ANL k_eff fresh LEU core (Monte Carlo)", v["k_mc"][1], ".3f")
    r.kv("two-group bare - ANL diffusion", d["k"] - v["k_anl"], "+.4f")
    r.save("companion/ch09/expected/six_factor.txt")


if __name__ == "__main__":
    main()
