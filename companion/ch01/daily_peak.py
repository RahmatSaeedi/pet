"""Chapter 1 lesson: from annual demand to the design day (Poisson day-to-day
variation). For the P50 demand of years 6 and 10 (WE 1-5), with 2 and 3
scanners: probability that a day's referrals exceed capacity, expected
patients turned away per day, and the 90th/95th percentile day.
"""
from __future__ import annotations

from inputs import data, model
from homayoun.report import Report
import we5_mc


# [start: solve]
def solve():
    wd = data.reg("campus.work_days")
    per_scanner = model.capacity_per_day(1, data.reg("pet.day_hours"),
                                         data.reg("pet.availability"),
                                         data.reg("pet.slot_min"))
    _, n = we5_mc.simulate(1)
    p50 = we5_mc.summary(n, 0, 0)[1]
    rows = []
    for year in (6, 10):
        mean = p50[year - 1] / wd
        for scanners in (2, 3):
            cap = per_scanner * scanners
            p_over, excess, d90, d95 = model.poisson_day(mean, cap)
            rows.append((year, mean, scanners, cap, p_over, excess, d90, d95,
                         excess * wd))
    return rows
# [end: solve]


def main():
    r = Report()
    r.line("Daily referrals ~ Poisson(mean = P50 annual demand / work days)")
    r.line()
    tab = [[y, m, s, c, 100 * p, e, d90, d95, ea] for y, m, s, c, p, e, d90, d95, ea in solve()]
    r.table(["year", "mean/d", "scan", "cap/d", "P(>cap) %", "excess/d",
             "P90 d", "P95 d", "excess/a"], tab,
            ["d", ".1f", "d", "d", ".1f", ".2f", "d", "d", ".0f"])
    r.save("companion/ch01/expected/daily_peak.txt")


if __name__ == "__main__":
    main()
