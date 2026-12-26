"""Shared causes: the same single-unit outage probability, but outages that come together.

Two questions on the ten published weekly capacities:
 (1) planned weeks: what if every unit were off at random for its own planned
     share of the year (1 - weeks/52)?  (2) shared cause: with probability c one
     event stops all European units; q of every unit stays 0.15 by construction.
Every answer is printed twice: for the ten published units, and without MURR,
whose customer stopped in 2023.  A three-unit market is worked by hand first.
"""
from __future__ import annotations

from itertools import product

import common as c
from common import data, model
from homayoun.report import Report

EUROPE = ("BR-2", "HFR", "LVR-15", "MARIA")


# [start: below]
def p_below(cap, q, need):
    """Sum over all subsets: P(available capacity < need), independent units."""
    tot = 0.0
    for out in product((0, 1), repeat=len(cap)):        # 1 = the unit is out
        p, left = 1.0, 0.0
        for x, qi, o in zip(cap, q, out):
            p *= qi if o else 1.0 - qi
            left += 0.0 if o else x
        tot += p * (left < need)
    return tot
# [end: below]


def table(skip: str | None = None):
    t = {k: v for k, v in model.reactor_table().items() if k != skip}
    return list(t), [float(v["per_week"]) for v in t.values()], [v["weeks"] for v in t.values()]


def q_prime(cc: float, q: float) -> float:
    """Independent part of a unit's outage: q = cc + (1 - cc) q'."""
    return (q - cc) / (1.0 - cc)


def shared(cc: float, q: float, need: float, skip: str | None = None) -> float:
    """P(short) when a common event of probability cc stops every European unit
    and the independent part is lowered so that each unit's total stays q."""
    names, cap, _ = table(skip)
    qi = q_prime(cc, q)
    q_ev = [1.0 if n in EUROPE else q for n in names]
    q_no = [qi if n in EUROPE else q for n in names]
    return cc * p_below(cap, q_ev, need) + (1.0 - cc) * p_below(cap, q_no, need)


def toy(cc: float = 0.05, q: float = 0.2):
    """Market 5, 4, 3 with need 6; an event of probability cc stops 5 and 4 together."""
    qi = q_prime(cc, q)
    no = p_below([5, 4, 3], [qi, qi, q], 6)
    ev = p_below([5, 4, 3], [1.0, 1.0, q], 6)
    return dict(qi=qi, no=no, ev=ev, p=cc * ev + (1 - cc) * no, p0=p_below([5, 4, 3], [q] * 3, 6),
                rows=[qi * qi * (1 - q), qi * (1 - qi) * q, (1 - qi) * qi * q, qi * qi * q])


def main():
    d, need = c.DEMAND_WEEK, 1.35 * c.DEMAND_WEEK
    q = float(data.reg("ch27.unit_out_probability"))
    r = Report()
    s = toy()
    r.line("Units 5, 4, 3; need 6; q = 0.2; one event, c = 0.05, stops 5 and 4 together")
    r.kv("independent part q' of units 5 and 4", s["qi"], ".4f")
    for lab, x in zip(("5 and 4 out", "5 and 3 out", "4 and 3 out", "all out"), s["rows"]):
        r.kv(f"  no event: {lab}", x, ".4f")
    r.kv("P(short | no event)", s["no"], ".4f")
    r.kv("P(short | event)", s["ev"], ".4f")
    r.kv("P(short), shared cause", s["p"], ".4f")
    r.kv("P(short), all independent", s["p0"], ".4f")
    for skip in (None, c.STOPPED):
        r.line()
        r.line("=" * 60)
        r.line("ten published units" if skip is None else f"without {skip}")
        block(r, skip, q, d, need)
    r.save("companion/ch27/expected/l_common.txt")


def block(r, skip, q, d, need):
    names, cap, weeks = table(skip)
    r.line("Shared causes and planned weeks")
    eu = sum(x for n, x in zip(names, cap) if n in EUROPE)
    r.kv("European units, weekly sum", eu, ".0f")
    r.kv("the other units, weekly sum", sum(cap) - eu, ".0f")
    r.kv("P(rest < 10 000 | Europe out)",
         p_below(cap, [1.0 if n in EUROPE else q for n in names], d), ".4f")
    r.kv("P(rest < 13 500 | Europe out)",
         p_below(cap, [1.0 if n in EUROPE else q for n in names], need), ".4f")
    r.line()
    p0, n0 = shared(0.0, q, d, skip), shared(0.0, q, need, skip)
    r.table(["c", "P(< D)", "ratio", "P(< 1.35 D)", "ratio"],
            [[x, shared(x, q, d, skip), shared(x, q, d, skip) / p0,
              shared(x, q, need, skip), shared(x, q, need, skip) / n0]
             for x in (0.0, 0.005, 0.01, 0.02, 0.05)], [".3f", ".5f", ".2f", ".5f", ".2f"])
    qe = [q_prime(0.01, q) if n in EUROPE else q for n in names]
    r.kv("P_no for c = 0.01", p_below(cap, qe, d), ".5f")
    r.line("c = probability of the common event in a week; q of every unit stays 0.15")
    r.line()
    qp = [1.0 - w / 52.0 for w in weeks]
    r.table(["unit", "weeks", "planned-off share"], [[n, w, x] for n, w, x in zip(names, weeks, qp)],
            ["s", ".0f", ".3f"])
    r.kv("capacity-weighted planned-off share", sum(a * b for a, b in zip(cap, qp)) / sum(cap), ".3f")
    r.kv("random calendar: P(< D)", p_below(cap, qp, d), ".4f")
    r.kv("random calendar: P(< 1.35 D)", p_below(cap, qp, need), ".4f")
    r.kv("  weeks per year (< D)", 52 * p_below(cap, qp, d), ".1f")
    r.kv("  weeks per year (< 1.35 D)", 52 * p_below(cap, qp, need), ".1f")


if __name__ == "__main__":
    main()
