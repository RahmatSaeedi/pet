"""WE 5-8 (E): weekly Lu-177 supply - one supplier, two suppliers, or an
on-site reactor with a supplier as backup; and the cost of a one-week buffer
stock in extra activity (decay of Lu-177 over the buffer time).

Weekly availabilities: supply_market.supplier_week_availability and
reliability.daily_availability.research_reactor_week (teaching values).
Therapy doses per week from WE 5-5.
"""
from __future__ import annotations

import math

from common import data, model
from homayoun.report import Report
import we5_lcod


# [start: solve]
def solve():
    a_s = data.reg("supply_market.supplier_week_availability")
    a_r = data.reg("reliability.daily_availability")["research_reactor_week"]
    beta = data.reg("reliability.common_cause_beta")
    _, _, _, therapy, _ = we5_lcod.solve()
    per_week = therapy / 52.0
    cfg = {
        "1 supplier": a_s,
        "2 suppliers, CCF": model.identical_with_ccf(a_s, 2, beta),
        "reactor alone": a_r,
        "reactor + supplier": model.parallel_availability([a_r, a_s]),
    }
    rows = [(k, a, (1 - a) * 52, (1 - a) * 52 * per_week)
            for k, a in cfg.items()]
    th = data.half_life("Lu-177", "d")
    extra = math.exp(math.log(2) / th * 7.0)   # bought a week early
    return per_week, rows, extra
# [end: solve]


def main():
    per_week, rows, extra = solve()
    r = Report()
    r.line(f"Lu-177 therapy doses per week: {per_week:.1f}")
    r.line()
    r.table(["configuration", "avail./wk", "weeks lost/a", "doses lost/a"],
            [list(x) for x in rows], ["s", ".4f", ".2f", ".1f"])
    r.line()
    r.kv("activity to buy for a dose held 7 d", extra, ".3f", "x")
    r.save("companion/ch05/expected/we8_lu177.txt")


if __name__ == "__main__":
    main()
