"""WE 5-9 (G): supply risk register for option B - likelihood x consequence
scores (teaching values supply_market.supply_risks), ranked, with the
category used to decide the response (high >= 12, medium 6-11, low < 6)."""
from __future__ import annotations

from common import data
from homayoun.report import Report


def category(score: int) -> str:
    return "high" if score >= 12 else ("medium" if score >= 6 else "low")


# [start: solve]
def solve():
    risks = data.reg("supply_market.supply_risks")
    rows = [(name, l, c, l * c, category(l * c))
            for name, (l, c) in risks.items()]
    rows.sort(key=lambda x: -x[3])
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.table(["risk", "L", "C", "score", "class"], [list(x) for x in rows],
            ["s", "d", "d", "d", "s"])
    r.kv("high risks", sum(1 for x in rows if x[4] == "high"), "d")
    r.save("companion/ch05/expected/we9_risk.txt")


if __name__ == "__main__":
    main()
