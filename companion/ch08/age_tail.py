"""Lesson 8-c: how far from a point fission source do neutrons slow down?

Probability that a neutron reaches 0.625 eV farther than R from the source:
Monte Carlo (the histories of WE 8-5, same seed) against the Gaussian kernel
of age theory with tau from age theory and with tau from the Monte Carlo
<r^2>/6, for water and graphite.
"""
from __future__ import annotations

import math

import numpy as np

from common import age_table, data, mean_age, moderator, model
from homayoun.report import Report
from we5_mc import nuclide_list, sampler

RADII = {"H2O": [5.0, 10.0, 15.0, 20.0, 30.0], "graphite": [20.0, 40.0, 60.0, 80.0]}


def gauss_tail(R, tau):
    x = R / (2.0 * math.sqrt(tau))
    return math.erfc(x) + 2.0 * x / math.sqrt(math.pi) * math.exp(-x * x)


# [start: solve]
def solve():
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    n = int(data.reg("slowing08.mc_histories"))
    out = {}
    for m, radii in RADII.items():
        rng = np.random.default_rng(int(data.reg("slowing08.mc_seed")))
        comp = moderator(m)["nuclides"]
        nucs = nuclide_list(comp)
        r2, _ = model.mc_slowing_down(rng, n, sampler(), nucs, Ec)
        r = np.sqrt(r2)
        tau_at = mean_age(comp, Ec, table=age_table(comp))
        tau_mc = r2.mean() / 6.0
        out[m] = [(R, float(np.mean(r > R)), gauss_tail(R, tau_at),
                   gauss_tail(R, tau_mc)) for R in radii]
    return out
# [end: solve]


def main():
    out = solve()
    rep = Report()
    rep.line("P(r > R) at 0.625 eV from a point fission source")
    for m, rows in out.items():
        rep.line()
        rep.line(m)
        rep.table(["R (cm)", "Monte Carlo", "Gauss tau_AT", "Gauss tau_MC"],
                  [list(x) for x in rows], [".0f", ".4f", ".4f", ".4f"])
    rep.save("companion/ch08/expected/age_tail.txt")


if __name__ == "__main__":
    main()
