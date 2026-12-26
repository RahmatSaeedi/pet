"""Chapter 5 lesson: availability of 2 and 3 identical sources versus the
common-cause share beta (eq-ch05-ccf), single-source availability from the
register (reliability.daily_availability.regional_supplier)."""
from __future__ import annotations

from common import data, model
from homayoun.report import Report

BETAS = [0.0, 0.02, 0.05, 0.10, 0.20, 0.50, 1.0]


# [start: solve]
def solve():
    a = data.reg("reliability.daily_availability")["regional_supplier"]
    wd = data.reg("campus.work_days")
    rows = []
    for b in BETAS:
        a2 = model.identical_with_ccf(a, 2, b)
        a3 = model.identical_with_ccf(a, 3, b)
        rows.append((b, (1 - a2) * wd, (1 - a3) * wd))
    return a, wd, rows
# [end: solve]


def main():
    a, wd, rows = solve()
    r = Report()
    r.line(f"Single source availability {a:.2f}; days lost per {wd} days")
    r.line()
    r.table(["beta", "2 sources", "3 sources"], [list(x) for x in rows],
            [".2f", ".2f", ".2f"])
    r.kv("single source", (1 - a) * wd, ".2f", "days")
    r.save("companion/ch05/expected/ccf_table.txt")


if __name__ == "__main__":
    main()
