"""Xenon and samarium in the water-temperature coefficient: an estimate.

Xe-135 and Sm-149 have their lowest resonance near 0.1 eV. Warmer water puts
more thermal neutrons there, so both absorb more, compared with a 1/v
absorber. The logarithmic slope of the Westcott factor, d ln g / dT, times the
reactivity worth of the nuclide in the core is the change of the reactivity
per degree, if the numbers of atoms stay fixed (ANL changes only the water
temperature of a begin-of-cycle core in equilibrium).

Single-level Breit-Wigner shape, lowest resonance only. Check: the factor at
293.6 K against the library value of the Chapter 6 overlay. The two worths are
read BY NAME from Chapter 14 (companion/ch14/expected/handover.json).

This is an estimate. ANL does not give the parts of its coefficient, and the
leakage part of l_spectrum.py comes from another model: do not add them.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

from common import HERE, data
from homayoun.report import Report

KB = 8.617333e-5                                      # eV/K
H14 = os.path.join(os.path.dirname(HERE), "ch14", "expected", "handover.json")
KEYS = {"Xe-135": "xenon.equilibrium.worth_in_core_bol",
        "Sm-149": "samarium.equilibrium.worth_in_core"}


# [start: g]
def westcott(E0: float, width: float, T: float) -> float:
    """g(T): reaction rate in a Maxwell gas over that of a 1/v absorber with
    the same cross-section at 0.0253 eV."""
    E = np.logspace(-5, 0.5, 40001)
    sig = lambda e: 1 / np.sqrt(e) / ((e - E0) ** 2 + width ** 2 / 4)  # noqa: E731
    w = E * np.exp(-E / (KB * T))                     # Maxwell flux
    mean = np.trapezoid(sig(E) * w, E) / np.trapezoid(w, E)
    return 2 / math.sqrt(math.pi) * math.sqrt(T / 293.6) * mean / sig(0.0253)
# [end: g]


def solve(t0: float = 38.0, t1: float = 50.0):
    with open(H14, encoding="utf-8") as fh:
        worth = json.load(fh)
    res = data.reg("ch13.low_resonances")
    out = []
    for name in ("Xe-135", "Sm-149"):
        E0, width = res[name]
        g = [westcott(E0, width, t + 273.15) for t in (20.45, t0, t1)]
        slope = math.log(g[2] / g[1]) / (t1 - t0)
        w = float(worth[KEYS[name]]["value"])
        lib = data.nuclear()["neutron_xs"]["nuclides"][name]["g_g"]["value"]
        out.append(dict(name=name, g=g, lib=lib, slope=slope, worth=w, part=w * slope))
    return out


def main():
    out = solve()
    anl = float(data.reg("hrr.alpha_water_temperature")) * 1e5
    rep = Report()
    rep.line("Xe-135 and Sm-149 in warmer water, 38 to 50 C, fixed atom numbers")
    rep.table(["nuclide", "g 20 C", "library", "g 38 C", "g 50 C", "dlng/dT 1/K",
               "worth pcm", "pcm/K"],
              [[o["name"], o["g"][0], o["lib"], o["g"][1], o["g"][2], o["slope"],
                o["worth"] * 1e5, o["part"] * 1e5] for o in out],
              ["s", ".3f", ".3f", ".3f", ".3f", ".2e", ".0f", ".2f"])
    rep.kv("both", sum(o["part"] for o in out) * 1e5, ".1f", "pcm/K")
    rep.kv("ANL, all effects together", anl, ".2f", "pcm/K")
    rep.line("estimate; worths of Chapter 14, read by name")
    rep.save("companion/ch13/expected/l_absorbers.txt")


if __name__ == "__main__":
    main()
