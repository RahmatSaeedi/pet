"""Lesson b: infinite medium in two groups. For the fuel rows: k_inf, the
spectrum phi2/phi1 = S12/Sa2, the fast and thermal diffusion areas and the
migration area; the share of fast fission in k_inf. For the reflector
materials: the same lengths (no fission).
"""
from __future__ import annotations

import math

from common import BURNUPS, data, fuel, model, water, graphite, beryllium
from homayoun.report import Report


# [start: solve]
def solve():
    fuel_rows = []
    for bu, key in zip(data.reg("hrr_xs2g.burnups_pct"), BURNUPS):
        f = fuel(key)
        l1, l2, m2 = model.lengths(f)
        fast_share = (f.nSf1 / f.Sr1) / model.kinf(f)
        fuel_rows.append((bu, model.kinf(f), model.spectral_ratio_inf(f),
                          l1, l2, m2, fast_share))
    refl_rows = []
    for m in (water(), graphite(), beryllium()):
        l1, l2, m2 = model.lengths(m)
        refl_rows.append((m.name, l1, l2, m2, math.sqrt(l1), math.sqrt(l2)))
    return fuel_rows, refl_rows
# [end: solve]


def main():
    fuel_rows, refl_rows = solve()
    r = Report()
    r.line("Fuel cell (LEU), infinite medium; lengths in cm^2")
    r.table(["burnup %", "k_inf", "phi2/phi1", "L1^2", "L2^2", "M^2",
             "fast share"],
            [list(x) for x in fuel_rows],
            [".2f", ".4f", ".3f", ".2f", ".3f", ".2f", ".3f"])
    r.line()
    r.line("Reflector materials (no fission); L in cm")
    r.table(["material", "L1^2", "L2^2", "M^2", "L1", "L2"],
            [list(x) for x in refl_rows],
            ["s", ".2f", ".2f", ".1f", ".2f", ".2f"])
    r.save("companion/ch10/expected/infinite.txt")


if __name__ == "__main__":
    main()
