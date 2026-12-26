"""Lesson 8: weekly demand in 6-day curies and its growth (published NEA numbers)."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    g_m = float(data.reg("nea27.growth_mature"))
    g_e = float(data.reg("nea27.growth_emerging"))
    s_end = float(data.reg("nea27.share_mature_2022"))
    base = float(data.reg("nea27.demand_2014_base"))
    years = 8.0                                  # end of 2014 -> end of 2022
    s0 = model.back_out_start_share(s_end, years, g_m, g_e)
    fac = model.demand_growth_factor(s0, years, g_m, g_e)
    d22 = base * fac
    # share check: mature share at the end from the start share
    sm_end = s0 * (1 + g_m) ** years / fac
    # 2027: same shares, five more years
    fac5 = model.demand_growth_factor(sm_end, 5.0, g_m, g_e)
    d27 = d22 * fac5
    # the report's own baseline: +5 % from the 10 000
    return dict(s0=s0, fac=fac, d22=d22, sm_end=sm_end, fac5=fac5, d27=d27,
                d27_report=c.DEMAND_WEEK * (1 + float(
                    data.reg("nea27.demand_growth_to_2027_baseline"))))
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Lesson 8: global weekly Mo-99 demand, 6-day Ci per week at EOP")
    r.kv("2014 base (published)", float(data.reg("nea27.demand_2014_base")), ".0f")
    r.kv("mature share at end-2022 (published)", float(data.reg("nea27.share_mature_2022")), ".3f")
    r.kv("mature share at end-2014 (backed out)", s["s0"], ".4f")
    r.kv("growth factor 2014 -> 2022", s["fac"], ".4f")
    r.kv("demand end-2022 from the two rates", s["d22"], ".0f")
    r.kv("published end-2022 (approx.)", c.DEMAND_WEEK, ".0f")
    r.kv("check: mature share end-2022", s["sm_end"], ".3f")
    r.kv("2022 -> 2027 factor, same rates", s["fac5"], ".4f")
    r.kv("demand 2027 from the rates", s["d27"], ".0f")
    r.kv("demand 2027 (report: +5 %)", s["d27_report"], ".0f")
    r.line()
    # unit conversions of the demand
    th = c.T_MO_H
    eop = model.from_six_day(c.DEMAND_WEEK, th)
    r.kv("demand 10 000 six-day Ci in Bq", c.DEMAND_WEEK * c.CI, ".3e", "Bq")
    r.kv("same demand at EOP", eop, ".0f", "Ci")
    r.kv("same demand at EOP", eop * c.CI, ".3e", "Bq")
    exams = float(data.reg("nea27.exams_per_year"))
    r.kv("examinations per week (4e7 per year)", exams / 52.0, ".3e")
    r.kv("six-day Ci per examination", c.DEMAND_WEEK / (exams / 52.0) * 1000.0, ".1f", "mCi")
    r.save("companion/ch27/expected/l_demand.txt")


if __name__ == "__main__":
    main()
