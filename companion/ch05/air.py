"""Chapter 5 lesson: air transport - decay factor of the whole chain EOB ->
injection for a flight (route.air_hours, IAEA HHS No. 11) plus ground legs
(supply_market.air_ground_legs_min), with each nuclide's process time and
the wait before injection (WE 5-1)."""
from __future__ import annotations

import math

from common import data
from homayoun.report import Report

NUC = ["F-18", "Ga-68", "Cu-64", "Zr-89", "I-124"]


# [start: solve]
def solve():
    fly = data.reg("route.air_hours") * 60
    ground = data.reg("supply_market.air_ground_legs_min")
    wait = data.reg("route.wait_before_injection_min")
    proc = data.reg("route.process_to_dispatch_min")
    rows = []
    for n in NUC:
        th = data.half_life(n, "min")
        t = proc[n] + ground + fly + wait
        rows.append((n, t, math.exp(math.log(2) / th * t)))
    return fly, ground, rows
# [end: solve]


def main():
    fly, ground, rows = solve()
    r = Report()
    r.line(f"Flight {fly:.0f} min + ground legs {ground:.0f} min")
    r.line()
    r.table(["nuclide", "EOB->inj min", "decay factor"], [list(x) for x in rows],
            ["s", ".0f", ".2f"])
    r.save("companion/ch05/expected/air.txt")


if __name__ == "__main__":
    main()
