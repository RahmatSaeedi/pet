"""WE 5-2 (E): supply availability with N sources.

Daily FDG availability for one regional supplier, two identical regional
suppliers (independent, and with a beta-factor common cause), the on-site
chain, and the on-site chain with a regional backup (eq-ch05-parallel,
eq-ch05-ccf). Expected days per year with no FDG and patients affected
(Chapter 1 need).

solve() keeps the five rows that Chapters 38, 71 and 73 read: its backup pair
is independent (0.375 day, the number behind the reliability score 9.7).
compare() is what the book hands over: every pair with its shared cause, like
suppliers with beta 0.10 and unlike pairs (two suppliers on different roads;
the cyclotron with a supplier) with beta 0.02.
"""
from __future__ import annotations

from common import data, model, fdg_need_per_year
from homayoun.report import Report, write_csv


def diverse(a1: float, a2: float, beta: float) -> float:
    """Two units of different kinds: independent parts (1 - beta) u_i and a
    shared event of probability beta min(u_i) (rare-event sum)."""
    u1, u2 = 1 - a1, 1 - a2
    return 1 - ((1 - beta) * u1 * (1 - beta) * u2 + beta * min(u1, u2))


# [start: solve]
def solve():
    a = data.reg("reliability.daily_availability")
    beta = data.reg("reliability.common_cause_beta")
    wd = data.reg("campus.work_days")
    per_day = fdg_need_per_year() / wd
    reg, cyc = a["regional_supplier"], a["onsite_cyclotron"]
    configs = {
        "1 regional supplier": reg,
        "2 identical, independent": model.parallel_availability([reg, reg]),
        "2 identical suppliers, CCF": model.identical_with_ccf(reg, 2, beta),
        "on-site cyclotron": cyc,
        "cyclotron + regional backup": model.parallel_availability([cyc, reg]),
    }
    rows = [(k, p, (1 - p) * wd, (1 - p) * wd * per_day)
            for k, p in configs.items()]
    return per_day, beta, rows
# [end: solve]


# [start: compare]
def compare():
    """Five ways to get FDG, each pair WITH its shared cause: name, hole,
    days lost a year, patients a year."""
    a = data.reg("reliability.daily_availability")
    reg, cyc = a["regional_supplier"], a["onsite_cyclotron"]
    b, bd = (data.reg("reliability." + k) for k in ("common_cause_beta", "diverse_beta"))
    wd = data.reg("campus.work_days")
    per_day = fdg_need_per_year() / wd
    ways = {
        "one supplier": reg,
        "cyclotron alone": cyc,
        "two like suppliers": model.identical_with_ccf(reg, 2, b),
        "two unlike suppliers": diverse(reg, reg, bd),
        "cyclotron and a supplier": diverse(cyc, reg, bd),
    }
    return {k: (1 - p, (1 - p) * wd, (1 - p) * wd * per_day) for k, p in ways.items()}
# [end: compare]


def main():
    per_day, beta, rows = solve()
    ways = compare()
    bd = data.reg("reliability.diverse_beta")
    r = Report()
    r.line(f"FDG patients per working day {per_day:.1f}; CCF beta = {beta:.2f}")
    r.line()
    r.table(["configuration", "avail.", "days lost/a", "patients/a"],
            [list(x) for x in rows], ["s", ".5f", ".2f", ".0f"])
    r.line()
    r.kv("CCF days / independent days (same pair)", rows[2][2] / rows[1][2],
         ".1f")
    r.kv(f"cyclotron + backup, shared beta {bd:g}: days",
         ways["cyclotron and a supplier"][1], ".2f")
    r.kv("same: patients per year", ways["cyclotron and a supplier"][2], ".1f")
    r.line()
    r.line(f"The comparison of the book: like pair beta {beta:g}, unlike pair {bd:g}")
    r.table(["way", "hole", "days lost/a", "patients/a"],
            [[k, *v] for k, v in ways.items()], ["s", ".5f", ".2f", ".1f"])
    r.save("companion/ch05/expected/we2_reliability.txt")
    write_csv("diagrams/data/ch05-reliability.csv", ["idx", "days"],
              [[k + 1, round(v[1], 2)] for k, v in enumerate(ways.values())], spec=".4g")


if __name__ == "__main__":
    main()
