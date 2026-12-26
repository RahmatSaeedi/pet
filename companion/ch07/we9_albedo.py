"""WE 7-9 (A): thermal albedo of reflector slabs against thickness for the
HRR reflector materials (water, graphite 1.7 g/cm3) and for beryllium and
heavy water; the thickness that reaches 90, 95 and 99 % of the
semi-infinite albedo. Writes diagrams/data/ch07-albedo.csv."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from common import ex, graphite_hrr, model, moderator
from homayoun.report import Report, write_csv



def media():
    out = [("H2O", moderator("H2O")["D_cm"], moderator("H2O")["L_cm"])]
    dg, _, lg = graphite_hrr()
    out.append(("C 1.7", dg, lg))
    for n in ("Be", "D2O"):
        out.append((n, moderator(n)["D_cm"], moderator(n)["L_cm"]))
    return out


# [start: solve]
def solve():
    rows = []
    for name, d, ell in media():
        a_inf = model.albedo_slab(d, ell)
        need = []
        for frac in (0.90, 0.95, 0.99):
            t = brentq(lambda a: model.albedo_physical(d, ell, a)
                       - frac * a_inf, 1e-3, 50 * ell)
            need.append(t)
        rows.append((name, a_inf, model.albedo_physical(d, ell, 10.0),
                     model.albedo_physical(d, ell, 30.0), *need))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Thermal albedo (one group, P1); thickness for a share of alpha_inf")
    r.table(["medium", "a_inf", "a 10cm", "a 30cm", "t90 cm", "t95 cm",
             "t99 cm"], [list(x) for x in rows],
            ["s", ".4f", ".4f", ".4f", ".1f", ".1f", ".1f"])
    r.line()
    r.line("Graphite 1.7 g/cm3: what is lost, 1 - alpha, and the leakage of")
    r.line("the 30 cm water slab of WE 7-4 with that reflector on both sides")
    w = moderator("H2O")
    half = ex("albedo_slab")["thickness_cm"] / 2
    dg, ell = media()[1][1:]
    table = []
    for t in (18.7, 30.0, 68.2, 100.0):
        a = model.albedo_physical(dg, ell, t)
        g = model.albedo_to_ratio(a)
        leak = (w["L_cm"] / half) / (1 / math.tanh(half / w["L_cm"])
                                     + w["D_cm"] / (w["L_cm"] * g))
        table.append([t, a, 1 - a, (1 - a) / (1 - rows[1][1]), leak])
    r.table(["cm", "alpha", "1-alpha", "over limit", "slab leak"], table,
            [".1f", ".4f", ".4f", ".2f", ".4f"])
    r.save("companion/ch07/expected/we9_albedo.txt")
    ts = np.linspace(0.0, 120.0, 121)
    write_csv("diagrams/data/ch07-albedo.csv", ["t", "h2o", "c17", "be", "d2o"],
              [[t] + [model.albedo_physical(d, ell, t) for _, d, ell in media()]
               for t in ts])


if __name__ == "__main__":
    main()
