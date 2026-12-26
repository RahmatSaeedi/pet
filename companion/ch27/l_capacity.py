"""Lessons 9-10: capacity arithmetic from the published NEA tables."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve(skip: str | None = None):
    tab = {k: v for k, v in model.reactor_table().items() if k != skip}
    d = c.DEMAND_WEEK
    orc = float(data.reg("reliability.nea_orc_margin"))
    wk = model.weekly_sum(tab)
    yr_printed = model.yearly_sum(tab)
    yr_product = model.yearly_sum(tab, "weeks")
    avg_week = yr_printed / 52.0
    need = model.required_capacity(d, orc)
    n1 = model.n_minus_one(tab, d)
    shares = {k: v["per_week"] / wk for k, v in tab.items()}
    hhi = sum(s * s for s in shares.values())
    # N-1 on the yearly basis: lose the biggest annual contributor
    big = max(tab, key=lambda k: tab[k]["per_year"])
    rest_year = yr_printed - tab[big]["per_year"]
    return dict(tab=tab, d=d, orc=orc, wk=wk, yr_printed=yr_printed,
                yr_product=yr_product, avg_week=avg_week, need=need, n1=n1,
                hhi=hhi, big=big, rest_year=rest_year, demand_year=d * 52.0)
# [end: solve]


def six_table():
    """The six reactors of NEA 7743 Table 2 against the 2023 table."""
    t23 = data.reg("nea27.reactor_table_ndc2023")
    t25 = data.reg("nea27.reactor_table_nea7743")
    names = {"BR2": "BR-2", "SAFARI-1": "SAFARI-1", "LVR-15": "LVR-15",
             "MARIA": "MARIA", "HFR": "HFR", "OPAL": "OPAL"}
    return [(k, t25[k]["per_week"], t23[v]["per_week"]) for k, v in names.items()]


def main():
    s = solve()
    r = Report()
    r.line("Lesson 9: capacity of the current irradiators (NEA/NDC/R(2023)1)")
    rows = [(k, v["per_week"], v["weeks"], v["per_week"] * v["weeks"], v["per_year"])
            for k, v in s["tab"].items()]
    r.table(["reactor", "per week", "weeks", "week x weeks", "printed/yr"],
            [list(x) for x in rows], ["s", ".0f", ".0f", ".0f", ".0f"])
    r.line()
    r.kv("sum of weekly capacities", s["wk"], ".0f", "6-day Ci/wk")
    r.kv("sum of yearly (printed)", s["yr_printed"], ".0f", "6-day Ci/yr")
    r.kv("sum of weekly x weeks", s["yr_product"], ".0f", "6-day Ci/yr")
    r.kv("yearly / 52 = average weekly", s["avg_week"], ".0f", "6-day Ci/wk")
    r.kv("demand (end-2022)", s["d"], ".0f", "6-day Ci/wk")
    r.kv("demand per year", s["demand_year"], ".0f", "6-day Ci/yr")
    r.kv("demand + 35 % reserve", s["need"], ".0f", "6-day Ci/wk")
    r.line()
    r.kv("nameplate / demand", s["wk"] / s["d"], ".3f")
    r.kv("average weekly / demand", s["avg_week"] / s["d"], ".3f")
    r.kv("average weekly / (demand + 35 %)", s["avg_week"] / s["need"], ".3f")
    r.kv("share of yearly capacity at a demand-load",
         s["demand_year"] / s["yr_printed"], ".3f")
    r.line()
    r.line("N-1 on the weekly nameplate: lose the largest unit")
    r.kv("largest unit", s["n1"]["largest"], "s")
    r.kv("rest per week", s["n1"]["rest"], ".0f", "6-day Ci/wk")
    r.kv("rest / demand", s["n1"]["ratio"], ".3f")
    r.kv("largest annual contributor", s["big"], "s")
    r.kv("rest per year", s["rest_year"], ".0f", "6-day Ci/yr")
    r.kv("rest per year / demand per year", s["rest_year"] / s["demand_year"], ".3f")
    r.kv("HHI of weekly shares (10 units)", s["hhi"], ".3f")
    r.line()
    t = solve(c.STOPPED)
    r.line(f"the same without {c.STOPPED}")
    r.kv("sum of weekly capacities", t["wk"], ".0f", "6-day Ci/wk")
    r.kv("sum of yearly (printed)", t["yr_printed"], ".0f", "6-day Ci/yr")
    r.kv("yearly / 52", t["avg_week"], ".0f", "6-day Ci/wk")
    r.kv("nameplate / demand", t["wk"] / t["d"], ".3f")
    r.kv("average weekly / demand", t["avg_week"] / t["d"], ".3f")
    r.kv("rest without the largest", t["n1"]["rest"], ".0f", "6-day Ci/wk")
    r.kv("rest / demand", t["n1"]["ratio"], ".3f")
    r.kv("rest without the two largest", t["wk"] - 8600 - 6200, ".0f", "6-day Ci/wk")
    r.line()
    p = data.reg("nea27.processor_table_ndc2023")
    r.line("processing capacity of the same report (Table 2)")
    r.kv("eight processors, weekly sum", sum(p.values()), ".0f", "6-day Ci/wk")
    r.kv("   / demand", sum(p.values()) / t["d"], ".3f")
    r.kv("without MURR/NorthStar", sum(p.values()) - p["MURR/NorthStar"], ".0f", "6-day Ci/wk")
    r.kv("   / demand", (sum(p.values()) - p["MURR/NorthStar"]) / t["d"], ".3f")
    r.kv("   and without the largest", sum(p.values()) - p["MURR/NorthStar"] - max(p.values()), ".0f")
    r.save("companion/ch27/expected/l_capacity.txt")

    r = Report()
    r.line("Lesson 9: the two published tables for the same six reactors")
    t = six_table()
    r.table(["reactor", "NEA 7743", "NDC 2023", "difference"],
            [[a, b, c_, b - c_] for a, b, c_ in t], ["s", ".0f", ".0f", "+.0f"])
    r.kv("sum 7743 (six)", sum(x[1] for x in t), ".0f")
    r.kv("sum 2023 (same six)", sum(x[2] for x in t), ".0f")
    t18 = data.reg("nea27.reactor_table_2018")
    r.table(["reactor", "2018", "2023", "2025"],
            [[k, v, model.reactor_table()[k]["per_week"],
              data.reg("nea27.reactor_table_nea7743")[k]["per_week"]] for k, v in t18.items()],
            ["s", ".0f", ".0f", ".0f"])
    r.save("companion/ch27/expected/l_tables.txt")


if __name__ == "__main__":
    main()
