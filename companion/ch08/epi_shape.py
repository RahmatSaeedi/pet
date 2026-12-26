"""Lesson 8-h: how far is the epithermal spectrum of the mixture from 1/E?

Fit E*phi(E) ~ E^(-alpha) (flux per unit energy ~ 1/E^(1+alpha), the alpha
of the Hogdahl convention, Ch 6) to the ultra-fine spectrum of the HRR-like
mixture in four energy windows; and the same for pure water-like moderation
(the mixture without uranium and aluminium absorption: hydrogen and oxygen
only, same fission source).
"""
from __future__ import annotations

import numpy as np

from common import data, mixture, spectrum
from homayoun.report import Report

WINDOWS = [(1.0, 5.0), (30.0, 300.0), (1.0e3, 1.0e4), (1.0e4, 1.0e5)]


def fit(sp, lo, hi):
    E, y = sp["E"], sp["phi"]
    m = (E > lo) & (E < hi)
    slope = np.polyfit(np.log(E[m]), np.log(y[m]), 1)[0]
    return -slope


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    mix = mixture()
    full = spectrum(mix, T)
    water = dict(mix)
    water["U-238"] = mix["U-238"] * 1e-9          # no resonance absorber
    water["Al-27"] = 0.0
    mod = spectrum(water, T, with_235=False)
    rows = [(lo, hi, fit(full, lo, hi), fit(mod, lo, hi))
            for lo, hi in WINDOWS]
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("alpha in E*phi ~ E^(-alpha) (alpha < 0: harder than 1/E)")
    r.table(["window (eV)", "HRR mixture", "H and O only"],
            [[f"{lo:g}-{hi:g}", a, b] for lo, hi, a, b in rows],
            ["s", "+.4f", "+.4f"])
    r.save("companion/ch08/expected/epi_shape.txt")


if __name__ == "__main__":
    main()
