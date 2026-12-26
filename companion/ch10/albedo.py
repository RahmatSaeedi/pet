"""Lesson f: albedo of a reflector, group by group. For one group with
diffusion length L and coefficient D, a slab reflector of thickness T with
zero flux at its back has the albedo (eq-ch10-albedo)
    alpha = (1 - 2 (D/L) coth(T/L)) / (1 + 2 (D/L) coth(T/L)).
Each group is treated alone (no down-scatter coupling): the fast-group
albedo counts fast neutrons returned as fast, so it UNDERSTATES what a
moderating reflector returns (thermalized neutrons come back in group 2).
Transverse leakage from the HRR height included.
"""
from __future__ import annotations

import math

from slabcase import mats
from common import model
from homayoun.report import Report

THICK = [5.0, 10.0, 24.3, math.inf]


def albedo(d, kappa, t):
    c = 1.0 if math.isinf(t) else 1.0 / math.tanh(kappa * t)
    x = 2.0 * d * kappa * c
    return (1.0 - x) / (1.0 + x)


# [start: solve]
def solve():
    _, refl = mats()
    rows = []
    for name, r in refl.items():
        k1, k2, _ = model.reflector_params(r)
        rows.append((name, [albedo(r.D1, k1, t) for t in THICK],
                     [albedo(r.D2, k2, t) for t in THICK]))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("One-group albedo of each group alone, T = 5, 10, 24.3 cm, inf")
    head = ["material", "group"] + [f"T={t:g}" if not math.isinf(t) else "T=inf"
                                    for t in THICK]
    body = []
    for name, a1, a2 in rows:
        body.append([name, "fast"] + a1)
        body.append([name, "thermal"] + a2)
    r.table(head, body, ["s", "s"] + [".3f"] * len(THICK))
    r.save("companion/ch10/expected/albedo.txt")


if __name__ == "__main__":
    main()
