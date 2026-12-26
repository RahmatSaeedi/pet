"""WE 5-14 (M): closing assumption A-083 with delivery records (SYNTHETIC).

A regional supplier's record (supply_market.delivery_records: deliveries
and late or missed ones; synthetic teaching data) gives a Beta posterior
for its daily availability (uniform prior). The days lost per year and the
WE 5-2 result for one supplier are recomputed at the mean and at the
5 % quantile (the planning value).
"""
from __future__ import annotations

from common import data, model, fdg_need_per_year
from homayoun.report import Report


# [start: solve]
def solve():
    n, k = data.reg("supply_market.delivery_records")
    mean, lo, hi = model.beta_posterior(n, k)
    assumed = data.reg("reliability.daily_availability")["regional_supplier"]
    wd = data.reg("campus.work_days")
    per_day = fdg_need_per_year() / wd
    rows = [(name, a, (1 - a) * wd, (1 - a) * wd * per_day)
            for name, a in (("assumed (register)", assumed),
                            ("posterior mean", mean),
                            ("posterior 5 %", lo), ("posterior 95 %", hi))]
    return n, k, rows
# [end: solve]


def main():
    n, k, rows = solve()
    r = Report()
    r.line(f"{n} SYNTHETIC deliveries, {k} late or missed; uniform prior")
    r.line()
    r.table(["case", "avail.", "days lost/a", "patients/a"],
            [list(x) for x in rows], ["s", ".4f", ".1f", ".0f"])
    r.save("companion/ch05/expected/we14_records.txt")


if __name__ == "__main__":
    main()
