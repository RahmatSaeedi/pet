"""WE 5-1 (A), second part: the decay factor F = 2^(t/T1/2) that each
hospital of the Chapter 1 network needs for the first injection, for three
products made on the campus, with the process times of A-081 and the
hospital travel times of A-010 (eq-ch05-decay-factor); and the road speed
at which hospital C would fit under F_max = 5 for F-18.
"""
from __future__ import annotations

import math

from common import data
from homayoun.report import Report

NUC = ["F-18", "Ga-68", "Cu-64"]


# [start: solve]
def solve():
    proc = data.reg("route.process_to_dispatch_min")
    wait = data.reg("hospitals.first_injection_after_arrival_min")
    rows = []
    for key in ("h_a", "h_b", "h_c"):
        km, travel, _ = data.reg(f"hospitals.{key}")
        f = [2.0 ** ((proc[n] + travel + wait) / data.half_life(n, "min"))
             for n in NUC]
        rows.append((key[-1].upper(), km, travel, *f))
    f_max = data.reg("route.overfill_limits")[-1]
    th = data.half_life("F-18", "min")
    t_tr = th * math.log2(f_max) - proc["F-18"] - wait     # min
    km_c = data.reg("hospitals.h_c")[0]
    return rows, f_max, t_tr, km_c / (t_tr / 60.0)
# [end: solve]


def main():
    rows, f_max, t_tr, v_c = solve()
    r = Report()
    r.line("Decay factor F to the first injection at each hospital")
    r.table(["hospital", "km", "travel min", "F-18", "Ga-68", "Cu-64"],
            [list(x) for x in rows], ["s", "d", "d", ".2f", ".2f", ".3f"])
    r.line()
    r.kv(f"F-18 travel time allowed at F = {f_max:g}", t_tr, ".1f", "min")
    r.kv("speed needed to reach hospital C", v_c, ".0f", "km/h")
    r.save("companion/ch05/expected/we1_hospitals.txt")


if __name__ == "__main__":
    main()
