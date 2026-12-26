"""WE 27-10 (N): sum over all subsets, a four-unit market by hand and the ten
published units while the largest one is off by plan."""
from __future__ import annotations

from itertools import product

import common as c
from common import data, model
from homayoun.report import Report
from l_common import p_below, table


# [start: solve]
def by_hand(cap=(8, 6, 3, 3), q=0.1, need=10):
    """List every subset that leaves less than the need, with its probability."""
    rows = []
    for out in product((0, 1), repeat=len(cap)):
        lost = sum(x for x, o in zip(cap, out) if o)
        if sum(cap) - lost < need:
            k = sum(out)
            rows.append((k, lost, q ** k * (1 - q) ** (len(cap) - k)))
    return sorted(rows)
# [end: solve]


def main():
    r = Report()
    r.line("WE 27-10: subsets that leave a shortage (capacities 8, 6, 3, 3; need 10)")
    rows = by_hand()
    r.table(["units out", "lost", "probability"], [list(x) for x in rows],
            [".0f", ".0f", ".4f"])
    r.kv("sum", sum(x[2] for x in rows), ".4f")
    r.line()
    names, cap, _ = table()
    q0 = float(data.reg("ch27.unit_out_probability"))
    r.line("ten published units, independent outages")
    d, need = c.DEMAND_WEEK, 1.35 * c.DEMAND_WEEK
    r.table(["q", "P(< D)", "P(< 1.35 D)", "wk/a (< D)", "wk/a (< 1.35 D)"],
            [[q, p_below(cap, [q] * 10, d), p_below(cap, [q] * 10, need),
              52 * p_below(cap, [q] * 10, d), 52 * p_below(cap, [q] * 10, need)]
             for q in data.reg("ch27.unit_out_sweep")],
            [".2f", ".5f", ".5f", ".2f", ".2f"])
    q = [1.0 if n == "BR-2" else q0 for n in names]
    r.line("BR-2 off by plan, the other nine at q = 0.15")
    r.kv("P(< D)", p_below(cap, q, d), ".4f")
    r.kv("P(< 1.35 D)", p_below(cap, q, need), ".4f")
    r.save("companion/ch27/expected/we10_outage.txt")


if __name__ == "__main__":
    main()
