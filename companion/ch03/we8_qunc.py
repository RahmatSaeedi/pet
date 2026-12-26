"""WE 3-8 (M): how uncertain is a Q-value? Propagate the AME2020 mass
uncertainties into Q and the threshold of the PET reactions, check a
Monte Carlo against the quadrature sum, and compare the thresholds with
the values printed in the IAEA evaluation (Hermanne et al. 2021).

Output: expected/we8_qunc.txt
"""
from __future__ import annotations

import math

import numpy as np

import common
from common import data, model, Report, R

CHECKS = [("N-14_p_a_C-11", R("N-14", "p", ["a"], "C-11")),
          ("O-16_p_a_N-13", R("O-16", "p", ["a"], "N-13")),
          ("N-14_d_n_O-15", R("N-14", "d", ["n"], "O-15")),
          ("N-15_p_n_O-15", R("N-15", "p", ["n"], "O-15")),
          ("O-18_p_n_F-18", R("O-18", "p", ["n"], "F-18")),
          ("Ni-64_p_n_Cu-64", R("Ni-64", "p", ["n"], "Cu-64")),
          ("Ni-64_d_2n_Cu-64", R("Ni-64", "d", ["n", "n"], "Cu-64")),
          ("Te-124_p_n_I-124", R("Te-124", "p", ["n"], "I-124"))]


# [start: solve]
def budget(rx: model.Reaction) -> list[tuple[str, float]]:
    """Contribution of each mass excess to the variance of Q (keV^2)."""
    return [(x, (model.delta_unc(x) * 1000) ** 2)
            for x in rx.initial + rx.final if x != "g"]


def monte_carlo(rx: model.Reaction, n: int = 200000, seed: int = 3):
    """Sample every mass excess as an independent normal variable."""
    rng = np.random.default_rng(seed)
    q = np.zeros(n)
    for x in rx.initial:
        q += rng.normal(model.delta(x), model.delta_unc(x), n)
    for x in rx.final:
        if x != "g":
            q -= rng.normal(model.delta(x), model.delta_unc(x), n)
    return q.mean(), q.std()
# [end: solve]


def main() -> None:
    r = Report()
    r.line("Uncertainty of Q from AME2020 (independent mass excesses)")
    r.line()
    rows = []
    for key, rx in CHECKS:
        q, dq = rx.q(), rx.q_unc()
        mean, sd = monte_carlo(rx)
        b = budget(rx)
        top = max(b, key=lambda x: x[1])
        rows.append([rx.label(), q * 1000, dq * 1000, sd * 1000,
                     top[0], top[1] / sum(v for _, v in b)])
    r.table(["reaction", "Q keV", "sQ keV", "MC keV", "dominant",
             "share"], rows, ["s", ".2f", ".3f", ".3f", "s", ".3f"])
    r.line()
    r.line("Thresholds: this chapter vs the IAEA evaluation (MeV)")
    rows = []
    for key, rx in CHECKS:
        pub = data.reg(f"iaea_thresholds.{key}")
        ours = model.reaction_threshold(rx) if rx.q() < 0 else rx.q()
        dth = rx.q_unc()
        if rx.q() < 0:
            dth *= 1 + model.mass_mev(rx.projectile) / model.mass_mev(
                rx.target)
        rows.append([rx.label(), ours, dth * 1000, pub,
                     (ours - pub) * 1000])
    r.table(["reaction", "ours", "s keV", "IAEA", "diff keV"], rows,
            ["s", ".4f", ".3f", ".3f", "+.1f"])
    worst = max(rows, key=lambda x: abs(x[4]))
    r.line()
    r.kv("largest |difference|", f"{abs(worst[4]):.1f} keV ({worst[0]})")
    r.line("(Q > 0 rows compare Q itself: IAEA prints Q when it is positive)")
    r.line()
    r.line("Normal distribution: probability that |z| < k (lesson h)")
    for k in (1, 2, 3):
        r.kv(f"P(|z| < {k})", math.erf(k / math.sqrt(2.0)), ".4f")
    r.kv("P(|z| > 6)", math.erfc(6.0 / math.sqrt(2.0)), ".1e")
    r.save("companion/ch03/expected/we8_qunc.txt")


if __name__ == "__main__":
    main()
