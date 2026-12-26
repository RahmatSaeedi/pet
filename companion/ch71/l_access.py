r"""Lesson d-access: the decay factor F = 2**(t / T_half) from the end of
synthesis to the first injection at each hospital of Chapter 1's network,
for three campus products, against the cap F_max.  Chapter 5's rows are read
by calling its own program; the travel allowance and the road speed are built
here from the same register keys.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_access.py"""
import math

import common as c
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN

rows5, F_MAX, _, _ = c._in_chapter(5, c.load(5, "we1_hospitals").solve)
NUC = ["F-18", "Ga-68", "Cu-64"]
proc = c.data.reg("route.process_to_dispatch_min")
wait = c.data.reg("hospitals.first_injection_after_arrival_min")

# [start: access]
def decay_factor(nuc, travel_min):
    t = proc[nuc] + travel_min + wait                  # minutes after EOS
    return 2.0 ** (t / c.data.half_life(nuc, "min"))

def travel_allowed(nuc, f_max):
    """Longest road time (min) that keeps the factor at or under f_max."""
    th = c.data.half_life(nuc, "min")
    return th * math.log2(f_max) - proc[nuc] - wait
# [end: access]

r = Report()
r.line("Decay factor to the first injection (Chapter 5 hospitals)")
r.table(["hospital", "km", "road min", "F-18", "Ga-68", "Cu-64"],
        [[x[0], x[1], x[2], x[3], x[4], x[5]] for x in rows5],
        ["s", "d", "d", ".2f", ".2f", ".3f"])
r.line()
r.kv("cap on the decay factor (Chapter 5)", F_MAX, ".0f")
r.line()
r.line("share of the activity that decays before the first injection")
r.table(["hospital", "F-18", "Ga-68", "Cu-64"],
        [[x[0]] + [1.0 - 1.0 / x[k] for k in (3, 4, 5)] for x in rows5],
        ["s", ".3f", ".3f", ".3f"])
r.line()
r.line("longest road time that keeps the factor within the cap, min")
allowed = {n: travel_allowed(n, F_MAX) for n in NUC}
for n in NUC:
    r.kv(f"{n} road time allowed", allowed[n], ".1f", "min")
r.line()
r.line("road speed needed to reach each hospital within the cap, km/h")
rows = []
for x in rows5:
    row = [x[0], x[1]]
    for n in NUC:
        a = allowed[n]
        row.append(x[1] / (a / 60.0) if a > 0 else float("nan"))
    rows.append(row)
r.table(["hospital", "km", "F-18", "Ga-68", "Cu-64"], rows, ["s", "d", ".0f", ".0f", ".0f"])
r.line()
inside = [[x[0], *["yes" if x[k] <= F_MAX else "no" for k in (3, 4, 5)]] for x in rows5]
r.table(["hospital", "F-18", "Ga-68", "Cu-64"], inside, ["s", "", "", ""])
r.line()
r.line("F-18: hospitals inside each of Chapter 5's three caps (A-082)")
caps = list(c.data.reg("route.overfill_limits"))
r.table(["cap"] + [x[0] for x in rows5],
        [[cp] + ["yes" if x[3] <= cp else "no" for x in rows5] for cp in caps],
        [".0f", "", "", ""])
r.line()
r.line("process time to dispatch and wait before the first injection, min")
for n in NUC:
    r.kv(f"{n} process to dispatch", proc[n], "d", "min")
r.kv("wait before the first injection", wait, "d", "min")
r.kv("F-18 half-life", c.data.half_life("F-18", "min"), ".2f", "min")
r.kv("Ga-68 half-life", c.data.half_life("Ga-68", "min"), ".2f", "min")
r.kv("Cu-64 half-life", c.data.half_life("Cu-64", "min"), ".1f", "min")
r.kv("F-18 road time of the far hospital, min", rows5[2][2], "d")
r.kv("F-18 road time allowed, min", allowed["F-18"], ".1f")
r.kv("excess road time of the far hospital, min", rows5[2][2] - allowed["F-18"], ".1f")
if MAIN:
    r.save(c.out("l_access"))
    c.publish(acc_F18_far=rows5[2][3], acc_allowed_F18=allowed["F-18"],
              acc_speed_far_F18=rows5[2][1] / (allowed["F-18"] / 60.0))
