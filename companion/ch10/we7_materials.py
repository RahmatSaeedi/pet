"""WE 10-7 (A): which reflector material, for which thickness?

Slab of WE 10-1 (half-thickness 15 cm, fresh LEU, transverse leakage from
the HRR height). For each thickness (A-180) and each material (water,
graphite with the corrected removal, Be as published): k of the slab and
the reactivity gained over the water reflector of the same thickness.
Also the thickness at which each reflector reaches 95 % of its
infinite-thickness reactivity gain over the bare slab.
"""
from __future__ import annotations

import math

from scipy.optimize import brentq

from slabcase import mats, test_halfwidth
from common import data, model
from homayoun.report import Report


def k_of(f, r, a, t):
    return model.slab_k(f, r, a, t)


# [start: solve]
def solve():
    f, refl = mats()
    a = test_halfwidth()
    k_bare = model.k_bare(f, (math.pi / (2 * a)) ** 2)
    rows = []
    for t in data.reg("ch10.slab_reflector_cm"):
        ks = {n: k_of(f, r, a, t) for n, r in refl.items()}
        rows.append((t, ks))
    sat = {}
    for n, r in refl.items():
        k_inf_t = k_of(f, r, a, math.inf)
        gain = model.reactivity(k_inf_t, k_bare)
        sat[n] = (k_inf_t, brentq(
            lambda t: model.reactivity(k_of(f, r, a, t), k_bare) - 0.95 * gain,
            0.2, 200.0, xtol=1e-4))
    return a, k_bare, rows, sat
# [end: solve]


def main():
    a, k_bare, rows, sat = solve()
    r = Report()
    r.line(f"Slab half-thickness {a:.1f} cm; bare k = {k_bare:.5f}")
    r.line("rho gain over water of the same thickness, in pcm (1e-5)")
    r.table(["T cm", "k water", "k graphite", "k Be", "graphite pcm",
             "Be pcm"],
            [[t, ks["water"], ks["graphite"], ks["Be"],
              1e5 * model.reactivity(ks["graphite"], ks["water"]),
              1e5 * model.reactivity(ks["Be"], ks["water"])]
             for t, ks in rows],
            [".1f", ".5f", ".5f", ".5f", "+.0f", "+.0f"])
    r.line()
    r.table(["material", "k (T = inf)", "T for 95 % of gain cm"],
            [[n, k, t] for n, (k, t) in sat.items()],
            ["s", ".5f", ".1f"])
    r.save("companion/ch10/expected/we7_materials.txt")


if __name__ == "__main__":
    main()
