"""Lesson e-albedo: albedo of semi-infinite non-multiplying media and of
30 cm slabs (P1 partial currents, zero flux at the far extrapolated face)."""
from __future__ import annotations

import math

from common import MODERATORS, derived_from_table_ii3, graphite_hrr
from common import model, moderator
from scipy.optimize import brentq

from homayoun.report import Report
import lib_d


def media():
    out = [(n, moderator(n)["D_cm"],
            (moderator(n)["D_cm"] / moderator(n)["sigma_a_cm"]) ** 0.5)
           for n in MODERATORS]                  # L = sqrt(D/Sa)
    dg, _, lg = graphite_hrr()
    out.append(("C 1.7", dg, lg))
    da, _, la, _ = derived_from_table_ii3("Al", lib_d.awr("Al"))
    out.append(("Al", da, la))
    return out


# [start: solve]
def solve():
    rows = []
    for name, d, ell in media():
        a_inf = model.albedo_slab(d, ell)
        a30 = model.albedo_physical(d, ell, 30.0)
        rows.append((name, d, ell, 2 * d / ell, a_inf, a30))
    return rows


def saturation(d, ell):
    """Physical thickness at which (1) alpha reaches 95 % of alpha_inf and
    (2) 1 - alpha comes within 5 % of 1 - alpha_inf (the stricter test)."""
    a_inf = model.albedo_slab(d, ell)
    t1 = brentq(lambda a: model.albedo_physical(d, ell, a)
                - 0.95 * a_inf, 1e-6, 50 * ell)
    t2 = brentq(lambda a: 1 - model.albedo_physical(d, ell, a)
                - 1.05 * (1 - a_inf), 1e-6, 50 * ell)
    return t1, t2
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Albedo J-/J+ (P1): semi-infinite and 30 cm thick")
    r.table(["medium", "D cm", "L cm", "2D/L", "alpha inf", "alpha 30cm"],
            [list(x) for x in rows],
            ["s", ".3f", ".2f", ".4f", ".4f", ".4f"])
    r.line()
    r.line("Saturation thickness (physical, cm): (1) alpha = 0.95 alpha_inf;")
    r.line("(2) 1 - alpha = 1.05 (1 - alpha_inf)")
    sat = []
    for name, d, ell, *_ in rows:
        t1, t2 = saturation(d, ell)
        sat.append([name, t1, t1 / ell, t2,
                    (t2 + model.extrapolation_distance(d)) / ell])
    r.table(["medium", "(1) cm", "(1)/L", "(2) cm", "(2) a~/L"], sat,
            ["s", ".1f", ".2f", ".1f", ".2f"])
    r.line()
    name, d, ell = [x[:3] for x in rows if x[0] == "C 1.7"][0]
    at = 30.0 + model.extrapolation_distance(d)
    co = 1.0 / math.tanh(at / ell)
    r.line("Graphite 1.7 g/cm3, 30 cm: the hand calculation")
    r.kv("a~ = 30 + d_ex", at, ".3f", "cm")
    r.kv("a~/L", at / ell, ".5f")
    r.kv("tanh, coth", f"{math.tanh(at / ell):.4f}, {co:.4f}")
    a30 = model.albedo_physical(d, ell, 30.0)
    a_inf = model.albedo_slab(d, ell)
    r.kv("gamma 30 cm, semi-infinite", f"{model.albedo_to_ratio(a30):.4f}, "
         f"{model.albedo_to_ratio(a_inf):.4f}")
    r.kv("(1 - alpha_30)/(1 - alpha_inf)", (1 - a30) / (1 - a_inf), ".3f")
    r.kv("absorbed/returned (1-a)/a, water", (1 - rows[0][4]) / rows[0][4],
         ".4f")
    r.kv("4 D/L, water", 4 * rows[0][1] / rows[0][2], ".4f")
    r.save("companion/ch07/expected/albedo_table.txt")


if __name__ == "__main__":
    main()
