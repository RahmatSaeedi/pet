"""Chapter 5 lesson: concentration of the global Mo-99 reactor supply (NEA
No. 7743 Table 2) - shares, Herfindahl index, and the n-1 test against the
NEA weekly demand with the +35 % outage reserve."""
from __future__ import annotations

from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    cap = data.reg("supply_market.mo99_reactor_capacity")
    demand = data.reg("reliability.nea_mo99_weekly_demand")
    orc = data.reg("reliability.nea_orc_margin")
    total = sum(cap.values())
    shares = {k: v / total for k, v in cap.items()}
    h = model.hhi(list(shares.values()))
    margin = model.n_minus_1_margin(list(cap.values()), demand, orc)
    return cap, total, shares, h, 1.0 / h, demand, orc, margin
# [end: solve]


def main():
    cap, total, shares, h, n_eq, demand, orc, margin = solve()
    r = Report()
    r.line("Mo-99 reactor capacity, 6-day Ci per week (NEA No. 7743)")
    r.line()
    r.table(["reactor", "capacity", "share %"],
            [[k, v, 100 * shares[k]] for k, v in cap.items()], ["s", "d", ".1f"])
    r.kv("total listed capacity", total, "d", "6-day Ci/wk")
    r.kv("Herfindahl index (shares)", h, ".3f")
    r.kv("equivalent number of equal suppliers", n_eq, ".1f")
    r.kv("demand x (1 + ORC)", demand * (1 + orc), ".0f", "6-day Ci/wk")
    r.kv("n-1 margin (capacity - largest) / need", margin, ".2f")
    r.save("companion/ch05/expected/supply_concentration.txt")


if __name__ == "__main__":
    main()
