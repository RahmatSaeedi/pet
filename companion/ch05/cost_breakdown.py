"""Chapter 5 lesson: annual cost breakdown of options A and B for the FDG
need (WE 5-5): annualized capital, fixed operating, variable, total; and an
illustrative split of the fixed cost (people, service, other)."""
from __future__ import annotations

from common import data, model, fdg_need_per_year
from homayoun.report import Report


# [start: solve]
def solve():
    d = fdg_need_per_year()
    r = data.reg("costs.discount_rate")
    life, capex = data.reg("costs.lifetime_a"), data.reg("costs.capex_M")
    fixed = data.reg("costs.fixed_opex_M")
    var = data.reg("costs.variable_per_dose")
    rows = []
    for k in ("A", "B"):
        cap = capex[k] * model.crf(r, life[k])
        v = var[k] * d / 1e6
        tot = cap + fixed[k] + v
        rows.append((k, cap, fixed[k], v, tot, 100 * cap / tot))
    return d, rows
# [end: solve]


def fixed_split():
    """(people, service and parts, other, sum) of the fixed cost, M/yr. The
    split is illustrative; the sum is tested against costs.fixed_opex_M."""
    x, capex = data.reg("costs.fixed_split"), data.reg("costs.capex_M")
    out = {}
    for k in ("A", "B"):
        parts = (x["people"][k] * x["per_person_M"],
                 x["service_share_of_capex"] * capex[k], x["other_M"][k])
        assert abs(sum(parts) - data.reg("costs.fixed_opex_M")[k]) < 1e-9
        out[k] = (*parts, sum(parts))
    return out


def main():
    d, rows = solve()
    r = Report()
    r.line(f"Annual cost, million currency units; {d:.0f} FDG doses per year")
    r.line()
    r.table(["option", "capital", "fixed", "variable", "total", "capital %"],
            [list(x) for x in rows], ["s", ".2f", ".2f", ".2f", ".2f", ".1f"])
    r.line()
    r.line("The fixed cost, illustrative split")
    r.table(["option", "people", "service", "other", "sum"],
            [[k, *v] for k, v in fixed_split().items()], ["s", ".2f", ".2f", ".2f", ".2f"])
    r.save("companion/ch05/expected/cost_breakdown.txt")


if __name__ == "__main__":
    main()
