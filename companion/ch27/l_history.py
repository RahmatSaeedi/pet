"""Lesson 12: how much of the published weekly capacity sits on which target type."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    tab = model.reactor_table()
    groups = {"LEU targets": 0.0, "HEU targets": 0.0, "enriched Mo-98": 0.0}
    fuel = {"LEU fuel": 0.0, "HEU fuel": 0.0}
    for k, v in tab.items():
        t = v["targets"]
        key = {"HEU": "HEU targets", "LEU": "LEU targets"}.get(
            t, "enriched Mo-98")
        groups[key] += v["per_week"]
        fuel[v["fuel"] + " fuel"] += v["per_week"]
    return groups, fuel, model.weekly_sum(tab)
# [end: solve]


def main():
    groups, fuel, tot = solve()
    r = Report()
    r.line("Lesson 12: weekly capacity by target type (NEA/NDC/R(2023)1 Table 1)")
    r.table(["target type", "6-day Ci/wk", "share of sum %"],
            [[k, v, 100 * v / tot] for k, v in groups.items()], ["s", ".0f", ".1f"])
    r.kv("sum", tot, ".0f")
    r.line()
    r.table(["reactor fuel", "6-day Ci/wk", "share of sum %"],
            [[k, v, 100 * v / tot] for k, v in fuel.items()], ["s", ".0f", ".1f"])
    r.line("the reactor-fuel and target conversions are two different columns")
    r.line()
    r.line("conversion dates (NEA No. 7743 sec. 2.1), years")
    cd = data.reg("nea27.conversion_dates")
    for k, v in cd.items():
        r.line(f"  {k}: {v}")
    r.line()
    yrs = [2011, 2014, 2017, 2018, 2018, 2023]
    r.kv("first RERTR year (1978) to IRE 2023", 2023 - 1978, ".0f", "years")
    r.kv("span of the six dated target/fuel steps", max(yrs) - min(yrs), ".0f", "years")
    r.save("companion/ch27/expected/l_history.txt")


if __name__ == "__main__":
    main()
