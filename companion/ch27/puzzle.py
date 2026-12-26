"""The chapter puzzle: one shipment, 1000 Ci at the end of processing.

Invented (tag c): the shipment, its times and the people.  Published (tag b): the
definition of the six-day curie.  Evaluated (tag a): half-life and yield.
"""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report
from l_ladder import solve as ladder


# [start: solve]
def solve():
    th = c.T_MO_H
    a_eop = float(data.reg("ch27.puzzle_activity_ci"))
    t_arr = float(data.reg("ch27.puzzle_arrival_hours"))
    times = [("EOB", -c.DELAY_H), ("EOP", 0.0), ("arrival", t_arr), ("six", 144.0)]
    rows = [(n, t, a_eop * model.decay_factor(t, th)) for n, t in times]
    paid = rows[-1][2]
    lad = ladder()
    fis = paid * lad["six"]
    return dict(rows=rows, paid=paid, fis=fis, fis_check=a_eop * lad["eop"],
                mg=model.mass_fissioned_g(fis, c.molar("U-235")) * 1e3,
                kw=fis / (c.T_IRR_D * 86400.0) / c.FPJ / 1e3,
                gj=fis / c.FPJ / 1e9)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Puzzle: 1000 Ci shipped at EOP")
    r.table(["moment", "h after EOP", "Ci", "GBq"],
            [[n, t, a, a * 37.0] for n, t, a in s["rows"]], ["s", ".0f", ".1f", ".0f"])
    r.kv("six-day curies paid for", s["paid"], ".1f")
    r.kv("fissions behind the shipment", s["fis"], ".4e")
    r.kv("same from 1000 Ci at EOP", s["fis_check"], ".4e")
    r.kv("U-235 fissioned", s["mg"], ".0f", "mg")
    r.kv("fission power over 5 d", s["kw"], ".1f", "kW")
    r.kv("fission energy", s["gj"], ".1f", "GJ")
    r.save("companion/ch27/expected/puzzle.txt")


if __name__ == "__main__":
    main()
