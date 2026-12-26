"""Lesson 8-e: which U-238 resonances carry the resonance absorption?

For the HRR-like mixture (dilution of WE 8-2), the NR effective integral of
each s-wave resonance below 1 keV taken alone (293.6 K), its infinite-
dilution integral and its self-shielding factor; the ten largest and the
cumulative share of the total.
"""
from __future__ import annotations

import math

import numpy as np

from common import data, dilution_u238, mixture, model, u238_resonances
from homayoun.report import Report


def single(E0, Gn, Gg, awr, R, T, sd):
    G = Gn + Gg
    w = 60.0 * max(G, model.doppler_width(E0, awr, T)) * math.sqrt(
        1.0 + model.peak_sigma0(E0, Gn, Gg, awr) / sd)
    E = np.linspace(max(E0 - w, 0.3 * E0), E0 + w, 40001)
    cap, el, sp = model.slbw(E, [(E0, Gn, Gg)], awr, R, T)
    return (model.ri_numeric(E, cap, el, sp, sd, "NR"),
            float(np.trapezoid(cap, np.log(E))))


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    res, awr, R = u238_resonances()
    sd = dilution_u238(mixture())
    rows = []
    for E0, Gn, Gg in res:
        i_nr, i_inf = single(E0, Gn, Gg, awr, R, T, sd)
        rows.append((E0, Gn * 1e3, i_inf, i_nr, i_nr / i_inf))
    rows.sort(key=lambda x: -x[3])
    total = sum(x[3] for x in rows)
    cum = np.cumsum([x[3] for x in rows]) / total
    return sd, total, rows, cum
# [end: solve]


def main():
    sd, total, rows, cum = solve()
    r = Report()
    r.kv("dilution sigma_d per U-238 atom", sd, ".1f", "b")
    r.kv("sum of single-resonance NR integrals", total, ".2f", "b")
    r.line()
    r.line("Ten largest contributions (each resonance alone, NR, 293.6 K)")
    r.table(["E0 (eV)", "Gn (meV)", "I_inf (b)", "I_NR (b)", "f_B", "cum. share"],
            [list(x) + [c] for x, c in zip(rows[:10], cum[:10])],
            [".3f", ".3f", ".2f", ".2f", ".3f", ".3f"])
    n90 = int(np.searchsorted(cum, 0.9)) + 1
    r.kv("resonances needed for 90 % of I_NR", n90, "d")
    r.save("companion/ch08/expected/resonance_shares.txt")


if __name__ == "__main__":
    main()
