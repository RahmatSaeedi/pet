"""Lesson 10: fragility arithmetic (stock decay, ages, independent outages)."""
from __future__ import annotations

from itertools import product

import common as c
from common import data, model
from homayoun.report import Report

Q_DOWN = float(data.reg("ch27.unit_out_probability"))   # A-531 (tag c)
YEAR = 2026        # year of writing, for the ages


# [start: solve]
def solve(q: float = Q_DOWN, skip: str | None = None):
    tab = {k: v for k, v in model.reactor_table().items() if k != skip}
    cap = [v["per_week"] for v in tab.values()]
    d, orc = c.DEMAND_WEEK, float(data.reg("reliability.nea_orc_margin"))
    need = model.required_capacity(d, orc)
    keep = {t: model.decay_factor(24.0 * t, c.T_MO_H) for t in (1, 3, 7)}
    born = data.reg("nea27.reactor_table_nea7743")
    ages = {k: YEAR - v["commissioned"] for k, v in born.items()}
    p_below_d = p_below_need = 0.0
    for state in product((0, 1), repeat=len(cap)):          # 1 = unit is out
        p = 1.0
        for s in state:
            p *= q if s else 1.0 - q
        avail = sum(x for x, s in zip(cap, state) if not s)
        p_below_d += p * (avail < d)
        p_below_need += p * (avail < need)
    left, order = sum(cap), sorted(cap, reverse=True)
    # lose the largest, one by one
    steps = [left := left - x for x in order[:4]]
    return dict(keep=keep, ages=ages, d=d, need=need, p_d=p_below_d,
                p_need=p_below_need, steps=steps, q=q, tot=sum(cap))
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Lesson 10: fragility arithmetic")
    for t, v in s["keep"].items():
        r.kv(f"stock kept after {t} d", v, ".4f")
    r.kv("stock lost after 7 d", 1.0 - s["keep"][7], ".4f")
    r.line()
    r.table(["reactor", "age in 2026"], [[k, v] for k, v in s["ages"].items()],
            ["s", ".0f"])
    r.kv("mean age of the six", sum(s["ages"].values()) / len(s["ages"]), ".2f", "a")
    r.line()
    r.kv("unit out in a week, q (teaching)", s["q"], ".2f")
    r.kv("both BR-2 and HFR out, q^2", s["q"] ** 2, ".4f")
    r.kv("capacity of all ten units", s["tot"], ".0f", "6-day Ci/wk")
    for i, v in enumerate(s["steps"], 1):
        r.kv(f"left after the {i} largest are out", v, ".0f", "6-day Ci/wk")
    r.kv("demand", s["d"], ".0f", "6-day Ci/wk")
    r.kv("demand + 35 %", s["need"], ".0f", "6-day Ci/wk")
    r.kv("P(available < demand)", s["p_d"], ".5f")
    r.kv("P(available < demand + 35 %)", s["p_need"], ".5f")
    r.line()
    r.line(f"the same without {c.STOPPED}")
    t = solve(skip=c.STOPPED)
    r.kv("capacity of the nine units", t["tot"], ".0f", "6-day Ci/wk")
    for i, v in enumerate(t["steps"], 1):
        r.kv(f"left after the {i} largest are out", v, ".0f", "6-day Ci/wk")
    r.kv("P(available < demand)", t["p_d"], ".5f")
    r.kv("   one week in", 1 / t["p_d"] / 52, ".2f", "a")
    r.kv("P(available < demand + 35 %)", t["p_need"], ".5f")
    r.line()
    r.table(["q", "P, ten units", "P, nine units"],
            [[q, solve(q)["p_d"], solve(q, c.STOPPED)["p_d"]]
             for q in data.reg("ch27.unit_out_sweep")], [".2f", ".5f", ".5f"])
    r.save("companion/ch27/expected/l_fragile.txt")


if __name__ == "__main__":
    main()
