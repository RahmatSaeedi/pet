"""Lesson 13-b: void reactivity of the LEU core from the ANL tables.

Whole-core voids (Table 5, densities 0.900 and 0.800 g/cm3 against 0.993) and
local voids of single elements (Table 8). The void fraction is measured from
the 38 C density: x = 1 - rho/0.993.
"""
from __future__ import annotations

import numpy as np

from common import data, dollar
from homayoun.report import Report


# [start: solve]
def solve():
    d = data.reg("hrr_safety13.anl_water_density_leu")
    rho = np.array(d["rho_gcm3"], float)
    dr = np.array(d["drho_1000"], float) * 1e-3
    ref = 0.993
    rows = []
    for r_w, x in zip(rho, dr):
        if r_w < ref:
            void = (ref - r_w) / ref * 100            # percent void
            rows.append((r_w, void, x, x / void))
    loc = data.reg("hrr_safety13.anl_local_void_leu")
    v95, v90 = (ref - 0.95) / ref * 100, (ref - 0.90) / ref * 100
    local = [(e, a / v95 * 1e-3, b / v90 * 1e-3) for e, a, b in
             zip(loc["elements"], loc["drho_1000_095"], loc["drho_1000_090"])]
    n_fuel = data.reg("hrr.n_standard") + data.reg("hrr.n_control")
    return rows, local, loc["all_core_090"] * 1e-3, n_fuel, v90
# [end: solve]


def main():
    rows, local, all90, n_fuel, v90 = solve()
    D = dollar()
    rep = Report()
    rep.line("Whole-core water density change, LEU (Table 5), void from 0.993")
    rep.table(["rho g/cm3", "void %", "drho pcm", "pcm per % void", "$ per % void"],
              [[r, v, x * 1e5, x / v * 1e5 * 100 / 100, x / v / D]
               for r, v, x, _ in rows], [".3f", ".2f", ".1f", ".2f", ".4f"])
    rep.line()
    rep.line("Local void of one element (Table 8, 5-group), per % void")
    rep.table(["element", "pcm/% at 0.95", "pcm/% at 0.90"],
              [[e, a * 1e5, b * 1e5] for e, a, b in local], ["", ".2f", ".2f"])
    mean_local = np.mean([b for _, _, b in local])
    rep.line()
    rep.kv("whole core at 0.90 (5-group)", -all90 * 1e5, ".1f", "pcm")
    rep.kv("  per % void", -all90 / v90 * 1e5, ".2f", "pcm/%")
    rep.kv("fuel elements in the core", n_fuel, "d")
    rep.kv("mean local worth x elements", -mean_local * n_fuel * v90 * 1e5, ".1f", "pcm")
    rep.kv("  ratio to whole-core worth", mean_local * n_fuel * v90 / all90, ".3f")
    rep.save("companion/ch13/expected/void.txt")


if __name__ == "__main__":
    main()
