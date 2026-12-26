"""Lesson j-sn: a transport sweep by hand. A slab of two cells, each half a
mean free path wide, with two directions mu = +-1/2 (weight 1), vacuum on
both sides, c = 1/2 and one source neutron per cm3 and second. In these
numbers the path through a cell is one mean free path. Four sweeps of source
iteration, the limit, and the neutron balance of the limit."""
from __future__ import annotations

import math

from common import sn
from homayoun.report import Report

ST, C, H, MU, S = 1.0, 0.5, 0.5, 0.5, 1.0
SWEEPS = 4


# [start: solve]
def sweep(q):
    """Rightward angular flux at the faces and cell averages, flat q."""
    tau = ST * H / MU
    faces, means, psi = [], [], 0.0
    for _ in range(2):
        out = psi * math.exp(-tau) + q / (2 * ST) * (1 - math.exp(-tau))
        means.append(q / (2 * ST) + (psi - out) / tau)
        faces.append(out)
        psi = out
    return tau, faces, means


def solve():
    phi, rows = 0.0, []
    for n in range(1, SWEEPS + 1):
        q = S + C * ST * phi
        tau, faces, means = sweep(q)
        phi = means[0] + means[1]      # symmetry: left-going is the mirror
        rows.append((n, q, faces[0], faces[1], means[0], means[1], phi))
    unit = sum(sweep(1.0)[2])
    limit = S * unit / (1 - C * ST * unit)
    q = S + C * ST * limit
    leak = 2 * MU * sweep(q)[1][1]
    absorbed = (1 - C) * ST * limit * 2 * H
    return tau, rows, unit, limit, leak, absorbed
# [end: solve]


def main():
    tau, rows, unit, limit, leak, absorbed = solve()
    sl = sn.Slab([(2 * H, 2, {"st": ST, "ss": C * ST, "s": S})], 2)
    phi = sl.fixed_source("vacuum")
    r = Report()
    r.line("Two cells of half a mean free path, mu = +-1/2, c = 1/2, S = 1")
    r.kv("path through a cell, in mean free paths", tau, ".3f")
    r.kv("exp(-path)", math.exp(-tau), ".3f")
    r.table(["sweep", "q", "psi face 1", "psi face 2", "mean 1", "mean 2",
             "phi"], [list(x) for x in rows],
            ["d", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.kv("flux for q = 1", unit, ".4f")
    r.kv("limit of the iteration", limit, ".4f")
    r.kv("the chapter's S_N program, same slab", phi[0], ".4f")
    r.kv("leakage, two faces", leak, ".4f")
    r.kv("absorption", absorbed, ".4f")
    r.kv("sum, and source S times 2h", leak + absorbed, ".4f")
    r.save("companion/ch07/expected/lesson_j_sweep.txt")


if __name__ == "__main__":
    main()
