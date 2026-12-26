"""WE 27-2 (A): from the end of irradiation to the 6-day curie."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    th = c.T_MO_H
    a_eob = 5000.0                      # Ci at EOB, teaching value (c)
    rows = []
    for d in (6.0, 12.0, 24.0):
        a_eop = a_eob * model.decay_factor(d, th)
        a_6 = model.to_six_day(a_eop, th)
        rows.append((d, a_eop, a_6, a_6 / a_eob))
    # inverse: EOB activity for 100 six-day Ci
    inv = []
    for d in (6.0, 12.0, 24.0):
        inv.append((d, 100.0 / model.eob_factor(d, th)))
    # sensitivity to the half-life: NEA's 66 h and the evaluation's 65.924 h
    f66 = model.eob_factor(12.0, c.NEA_T_MO_H)
    f_bk = model.eob_factor(12.0, th)
    # sensitivity to a one-hour change of the delay
    f13 = model.eob_factor(13.0, th)
    return a_eob, rows, inv, f66, f_bk, f13
# [end: solve]


def main():
    a_eob, rows, inv, f66, f_bk, f13 = solve()
    r = Report()
    r.line("WE 27-2: EOB to 6-day curie, A(EOB) = 5000 Ci")
    r.table(["delay h", "A(EOP) Ci", "A(6 d) Ci", "6d / EOB"],
            [list(x) for x in rows], [".0f", ".1f", ".1f", ".4f"])
    r.line()
    r.line("EOB activity needed for 100 six-day Ci")
    r.table(["delay h", "A(EOB) Ci"], [list(x) for x in inv], [".0f", ".1f"])
    r.line()
    r.kv("factor 12 h, T = 65.924 h", f_bk, ".5f")
    r.kv("factor 12 h, T = 66 h", f66, ".5f")
    r.kv("difference (base: 65.924 h value)", (f66 / f_bk - 1) * 100, "+.3f", "%")
    r.kv("one more hour of delay", (f13 / f_bk - 1) * 100, "+.3f", "%")
    r.save("companion/ch27/expected/we2_eob.txt")


if __name__ == "__main__":
    main()
