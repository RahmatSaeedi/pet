"""WE 27-9 (G): six numbers of a supply statement with their three hidden words:
when, where in the chain, per what - and what each number does not show."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report
from homayoun.chapters import load


# [start: solve]
def solve():
    d = load(27, "handover").build()
    v = {k: x["value"] for k, x in d.items()}
    f12 = v["sixday.factor.eob_to_6day.delay_12h"]
    cap = v["capacity.weekly_nameplate_sum"] / c.DEMAND_WEEK
    n1 = v["capacity.n_minus_1.rest_over_demand"]
    rows = [
        ("Ci at EOP per six-day Ci", 1.0 / v["sixday.factor.eop_to_6day"], "1",
         "EOP; per Ci left six days later", "when the product arrives"),
        ("Ci at EOB per six-day Ci", 1.0 / f12, "1",
         "EOB, 12 h before EOP; per six-day Ci", "the factor for another delay"),
        ("fission power, world demand",
         v["world.fission_power_lower_bound"], "MW",
         "targets, 5 d, 12 h, no loss; per 10 000 six-day Ci/wk",
         "the real power (a lower bound for this T and d)"),
        ("nameplate capacity / demand", cap, "1",
         "a week with all ten units; per end-2022 demand",
         "the capacity of a given week"),
        ("same without the largest", n1, "1",
         "same base", "any outage probability"),
        ("(n,g) specific activity", v["ng.specific_activity.5d_natural"],
         "Ci/g", "EOB, 5 d in the trap; per g natural Mo",
         "the work of a generator"),
    ]
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("WE 27-9: six numbers and their hidden words")
    r.table(["number", "value", "unit"], [list(x[:3]) for x in rows],
            ["s", ".4g", "s"])
    r.line()
    for x in rows:
        r.line(x[0] + ":")
        r.line("  when, where, per what: " + x[3])
        r.line("  does not show: " + x[4])
    r.save("companion/ch27/expected/we9_record.txt")


if __name__ == "__main__":
    main()
