"""WE 27-3 (E): the published table read for the year 2031.

Units whose printed estimated end of operation is 2030 or earlier are left out;
no new project is added.  A count on one table, not a forecast.  Printed twice:
the table as published, and without MURR, whose customer stopped in 2023.
"""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report
from l_demand import solve as dem

YEAR = 2031


# [start: solve]
def solve(skip: str | None = None):
    tab = model.reactor_table()
    left = {k: v for k, v in tab.items() if v["end"] >= YEAR and k != skip}
    d = dem()
    g_m, g_e = float(data.reg("nea27.growth_mature")), float(data.reg("nea27.growth_emerging"))
    s22 = float(data.reg("nea27.share_mature_2022"))
    fac = model.demand_growth_factor(s22, YEAR - 2022.0, g_m, g_e)
    dem31 = c.DEMAND_WEEK * fac
    wk, yr = model.weekly_sum(left), model.yearly_sum(left)
    big = max(v["per_week"] for v in left.values())
    return dict(left=left, fac=fac, dem=dem31, wk=wk, avg=yr / 52.0, big=big,
                rest=wk - big, need=1.35 * dem31, d22=d["d22"])
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("WE 27-3: the 2023 table, units with an estimated end after 2030")
    r.table(["reactor", "per week", "weeks", "per year"],
            [[k, v["per_week"], v["weeks"], v["per_year"]] for k, v in s["left"].items()],
            ["s", ".0f", ".0f", ".0f"])
    r.kv("weekly sum", s["wk"], ".0f")
    r.kv("average weekly (yearly / 52)", s["avg"], ".0f")
    r.kv("growth factor 2022 -> 2031", s["fac"], ".4f")
    r.kv("demand 2031 (two rates)", s["dem"], ".0f")
    r.kv("demand + 35 %", s["need"], ".0f")
    r.kv("weekly sum / demand", s["wk"] / s["dem"], ".3f")
    r.kv("average weekly / demand", s["avg"] / s["dem"], ".3f")
    r.kv("rest after the largest is lost", s["rest"], ".0f")
    r.kv("rest / demand", s["rest"] / s["dem"], ".3f")
    r.line()
    t = solve(c.STOPPED)
    r.line(f"the same without {c.STOPPED}")
    r.kv("weekly sum", t["wk"], ".0f")
    r.kv("average weekly", t["avg"], ".0f")
    r.kv("weekly sum / demand", t["wk"] / t["dem"], ".3f")
    r.kv("average weekly / demand", t["avg"] / t["dem"], ".3f")
    r.kv("rest after the largest is lost", t["rest"], ".0f")
    r.kv("rest / demand", t["rest"] / t["dem"], ".3f")
    r.save("companion/ch27/expected/we3_demand.txt")


if __name__ == "__main__":
    main()
