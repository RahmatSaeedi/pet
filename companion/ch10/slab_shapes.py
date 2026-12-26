"""Lesson g: the thermal hump in a reflector. The slab of WE 10-1
(half-thickness 15 cm, 24.3 cm reflector) with water, graphite and Be:
k, the position and height of the thermal peak in the reflector, the
spectral index phi1/phi2 at the core centre, at the interface and at the
thermal peak. Writes the flux shapes for the figure.
"""
from __future__ import annotations

import numpy as np

from slabcase import mats, thickness, test_halfwidth
from common import model
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    f, refl = mats()
    a, t = test_halfwidth(), thickness()
    x = np.linspace(0.0, a + t, 1581)
    rows, shapes = [], {}
    for name, r in refl.items():
        k = model.slab_k(f, r, a, t)
        p1, p2 = model.slab_fluxes(f, r, a, t, x, k)
        xp, yp = model.peak_position(x, p2, a)
        amp = model.slab_amplitudes(f, r, a, t, k)
        ip = np.argmin(abs(x - xp))
        rows.append((name, k, xp - a, yp / p2[0], p1[0] / p2[0],
                     amp["phi1_a"] / amp["phi2_a"], p1[ip] / p2[ip]))
        shapes[name] = (p1, p2)
    return x, rows, shapes
# [end: solve]


def main():
    x, rows, shapes = solve()
    r = Report()
    r.line("Slab a = 15 cm, reflector 24.3 cm; peak = thermal maximum in the")
    r.line("reflector (distance from the interface); index = phi1/phi2")
    r.table(["reflector", "k", "peak at cm", "peak/phi2(0)", "index centre",
             "interface", "at peak"],
            [list(z) for z in rows],
            ["s", ".5f", ".2f", ".3f", ".2f", ".2f", ".2f"])
    r.save("companion/ch10/expected/slab_shapes.txt")
    write_csv("diagrams/data/ch10-slab-shapes.csv",
              ["x", "w1", "w2", "g1", "g2"],
              [[x[i], shapes["water"][0][i], shapes["water"][1][i],
                shapes["graphite"][0][i], shapes["graphite"][1][i]]
               for i in range(0, len(x), 4)])


if __name__ == "__main__":
    main()
