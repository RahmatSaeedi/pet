"""Lesson 8-e: effective resonance integral of U-238 versus dilution.

All s-wave resonances of U-238 below 1 keV (ENDF/B-VIII.0 parameters via
Ch 6), single-level Breit-Wigner with Doppler broadening, pointwise
quadrature of the NR and WR flux shapes; the 0 K closed forms summed over
the same resonances; the Bondarenko self-shielding factor I_eff/I_inf.
"""
from __future__ import annotations

import math

import numpy as np

from common import data, dilution_u238, mixture, model, u238_resonances
from homayoun.report import Report, write_csv

DILUTIONS = [10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 1.0e4, 1.0e5]


def grid(n=200000):
    return np.logspace(math.log10(0.625), math.log10(1000.0), n)


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    Th = float(data.reg("slowing08.doppler_hot_K"))
    res, awr, R = u238_resonances()
    E = grid()
    cap, el, sp = model.slbw(E, res, awr, R, T)
    caph, elh, _ = model.slbw(E, res, awr, R, Th)
    I_inf = float(np.trapezoid(cap, np.log(E)))
    rows = []
    for sd in DILUTIONS:
        nr = model.ri_numeric(E, cap, el, sp, sd, "NR")
        wr = model.ri_numeric(E, cap, el, sp, sd, "WR")
        nrh = model.ri_numeric(E, caph, elh, sp, sd, "NR")
        nr0 = sum(model.ri_nr_closed(E0, Gn, Gg, awr, sp + sd)
                  for E0, Gn, Gg in res)
        wr0 = sum(model.ri_wr_closed(E0, Gn, Gg, awr, sd)
                  for E0, Gn, Gg in res)
        rows.append((sd, nr, wr, nrh, nr0, wr0, nr / I_inf))
    I_inf0 = sum(model.ri_infinite(E0, Gn, Gg, awr) for E0, Gn, Gg in res)
    return T, Th, len(res), I_inf, I_inf0, rows
# [end: solve]


def main():
    T, Th, n, I_inf, I_inf0, rows = solve()
    r = Report()
    r.kv("s-wave resonances below 1 keV", n, "d")
    r.kv(f"infinite-dilution RI, {T:g} K", I_inf, ".2f", "b")
    r.kv("infinite-dilution RI, 0 K closed form", I_inf0, ".2f", "b")
    r.line()
    r.line(f"I_eff (b) vs dilution sigma_d per U-238 atom (b); NR, WR at {T:g} K,")
    r.line(f"NR at {Th:g} K, 0 K closed forms; f = NR/I_inf (Bondarenko factor)")
    r.table(["sigma_d", "NR", "WR", f"NR {Th:g}K", "NR 0K", "WR 0K", "f"],
            [list(x) for x in rows], [".0f", ".2f", ".2f", ".2f", ".2f", ".2f", ".3f"])
    r.save("companion/ch08/expected/ieff_curve.txt")
    write_csv("diagrams/data/ch08-ieff.csv", ["sd", "nr", "wr", "nrh", "nr0"],
              [[x[0], x[1], x[2], x[3], x[4]] for x in rows])
    sd = dilution_u238(mixture())
    write_csv("diagrams/data/ch08-ieff-marks.csv", ["hx", "hy", "vx", "vy"],
              [[10.0, I_inf, sd, 5.0], [1.0e5, I_inf, sd, 300.0]])


if __name__ == "__main__":
    main()
