"""Lesson h-shape: bare-reactor flux shapes and their peak-to-average
ratios, closed form against numerical integration. Writes
diagrams/data/ch07-shapes.csv (flux against r/R~ for slab, cylinder,
sphere)."""
from __future__ import annotations

import math

import numpy as np
from scipy.special import j0

from common import model
from homayoun.report import Report, write_csv


# [start: solve]
def numeric_q(shape, weight, n=200001):
    u = np.linspace(0.0, 1.0, n)              # u = r / R~
    f = shape(u)
    avg = np.trapezoid(f * weight(u), u) / np.trapezoid(weight(u), u)
    return 1.0 / avg


def solve():
    slab = numeric_q(lambda u: np.cos(math.pi * u / 2), lambda u: 1 + 0 * u)
    cyl = numeric_q(lambda u: j0(model.J0_ZERO * u), lambda u: u)
    sph = numeric_q(lambda u: np.sinc(u), lambda u: u * u)
    rows = [("slab", slab, model.peak_to_average("slab")),
            ("inf. cylinder", cyl, model.peak_to_average("cylinder")),
            ("sphere", sph, model.peak_to_average("sphere")),
            ("fin. cylinder", cyl * slab, model.peak_to_average("fcyl")),
            ("box", slab ** 3, model.peak_to_average("box"))]
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Peak-to-average flux of bare reactors (d neglected)")
    r.table(["geometry", "numerical", "closed form"], [list(x) for x in rows],
            ["s", ".4f", ".4f"])
    r.save("companion/ch07/expected/shapes.txt")
    u = np.linspace(0.0, 1.0, 41)
    write_csv("diagrams/data/ch07-shapes.csv", ["u", "slab", "cyl", "sph"],
              [[x, math.cos(math.pi * x / 2), j0(model.J0_ZERO * x),
                float(np.sinc(x))] for x in u])


if __name__ == "__main__":
    main()
