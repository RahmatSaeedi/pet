"""WE 4-12 (E): when to replace a Ge-68/Ga-68 generator?

A generator is replaced every T months (T up to the 18-month shelf life).
A new generator serves more patients per day; an old one is cheaper per
month. Patients the generator cannot serve receive an external dose at an
illustrative price (A-064). The weekly service record comes from WE 4-4
(best elution schedule on every Ga-68 day). The table searches every three
months; a monthly search is printed below it.
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model
from homayoun.report import Report
import we4_life

MONTHS = [3, 6, 9, 12, 15, 18]


# [start: solve]
def policy(a_cal_gbq: float, price: float, dpw: int, months: float):
    weeks_all = we4_life.shelf_weeks()
    rows = we4_life.weekly(a_cal_gbq * 1000, dpw, weeks_all)
    w = math.floor(months * 365.25 / 12 / 7)
    part = rows[:w]
    def per_week(i):
        return sum(x[i] * dpw for x in part) / len(part)
    wk = data.reg("ga68.weeks_per_year")
    need, served = per_week(2) * wk, per_week(3) * wk
    batches = per_week(4) * wk
    return model.replacement_cost(price, months, served, need - served,
                                  batches,
                                  data.reg("econ04.cost_per_batch_EUR"),
                                  data.reg("econ04.price_external_dose_EUR"))


def solve():
    cases = [("1.85 GBq, 5 d/wk", data.reg("gen_ge68.a_cal_GBq"),
              data.reg("econ04.price_generator_EUR"), 5),
             ("3.70 GBq, 2 d/wk", data.reg("gen_ge68.a_cal_large_GBq"),
              data.reg("econ04.price_generator_large_EUR"), 2),
             ("3.70 GBq, 5 d/wk", data.reg("gen_ge68.a_cal_large_GBq"),
              data.reg("econ04.price_generator_large_EUR"), 5)]
    table = {name: [(t, policy(a, p, d, t)) for t in MONTHS]
             for name, a, p, d in cases}
    best = {name: min(v, key=lambda x: x[1]["per_patient"])
            for name, v in table.items()}
    return table, best
# [end: solve]


def monthly(a_cal_gbq: float, price: float, dpw: int):
    """The same cost with a search of every month from 3 to 18."""
    return [(t, policy(a_cal_gbq, price, dpw, t)) for t in range(3, 19)]


def coverage(a_cal_gbq: float, dpw: int, months: float) -> float:
    """Share of the patients served (%) up to the replacement."""
    rows = we4_life.weekly(a_cal_gbq * 1000, dpw, we4_life.shelf_weeks())
    part = rows[:math.floor(months * 365.25 / 12 / 7)]
    return 100.0 * sum(x[3] for x in part) / sum(x[2] for x in part)


def batches_per_year(a_cal_gbq: float, dpw: int, months: float) -> float:
    rows = we4_life.weekly(a_cal_gbq * 1000, dpw, we4_life.shelf_weeks())
    part = rows[:math.floor(months * 365.25 / 12 / 7)]
    return (sum(x[4] * dpw for x in part) / len(part)
            * data.reg("ga68.weeks_per_year"))


def yearly_parts():
    """Figure ch04-replace: [(months, generators, bought doses, total)] in
    thousand EUR a year, large generator, two gallium days a week."""
    price = data.reg("econ04.price_generator_large_EUR")
    ext = data.reg("econ04.price_external_dose_EUR")
    a = data.reg("gen_ge68.a_cal_large_GBq")
    rows_all = we4_life.weekly(a * 1000, 2, we4_life.shelf_weeks())
    wk = data.reg("ga68.weeks_per_year")
    out = []
    for t in range(3, 19):
        w = math.floor(t * 365.25 / 12 / 7)
        miss = sum((x[2] - x[3]) * 2 for x in rows_all[:w]) / w * wk
        tot = policy(a, price, 2, t)["annual"]
        out.append((t, 12.0 * price / t / 1000, miss * ext / 1000, tot / 1000))
    return out


def main():
    table, best = solve()
    r = Report()
    r.line("Cost per Ga-68 patient (EUR, external doses included) for a")
    r.line("replacement interval T (months):")
    r.line()
    rows = []
    for name, v in table.items():
        rows.append([name] + [x["per_patient"] for _, x in v])
    r.table(["case"] + [f"T={t}" for t in MONTHS], rows,
            ["s"] + [".0f"] * len(MONTHS))
    r.line()
    rows = []
    for name, (t, x) in best.items():
        rows.append([name, t, x["per_patient"], x["annual"] / 1000])
    r.table(["case", "best T", "EUR/patient", "kEUR/a"], rows,
            ["s", "d", ".0f", ".0f"])
    r.line()
    small = (data.reg("gen_ge68.a_cal_GBq"),
             data.reg("econ04.price_generator_EUR"))
    large = (data.reg("gen_ge68.a_cal_large_GBq"),
             data.reg("econ04.price_generator_large_EUR"))
    rows = []
    for name, (a, p), d in (("1.85 GBq, 5 d/wk", small, 5),
                            ("3.70 GBq, 2 d/wk", large, 2),
                            ("3.70 GBq, 5 d/wk", large, 5)):
        t, x = min(monthly(a, p, d), key=lambda v: v[1]["per_patient"])
        t3 = best[name][0]
        rows.append([name, t, x["per_patient"], coverage(a, d, t3),
                     coverage(a, d, 18)])
    r.line("Search of every month, and the share of patients served up to the")
    r.line("best three-month step and up to 18 months (%):")
    r.table(["case", "best month", "EUR/patient", "% at best T", "% at 18"],
            rows, ["s", "d", ".0f", ".1f", ".1f"])
    r.line()
    r.line("Cost of the batches, thousand EUR a year (500 EUR each):")
    cost = data.reg("econ04.cost_per_batch_EUR") / 1000.0
    rows = []
    for name, (a, _), d in (("3.70 GBq, 2 d/wk", large, 2),
                            ("3.70 GBq, 5 d/wk", large, 5)):
        rows.append([name] + [batches_per_year(a, d, t) * cost
                              for t in (3, 6, 9, 12, 13, 15, 18)])
    r.table(["case"] + [f"T={t}" for t in (3, 6, 9, 12, 13, 15, 18)], rows,
            ["s"] + [".1f"] * 7)
    r.save("companion/ch04/expected/we12_replacement.txt")


if __name__ == "__main__":
    main()
