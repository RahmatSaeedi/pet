"""Lesson f-money: capital recovery factor for a few rates and lifetimes
(eq-ch05-crf), the annuity factor checked by a direct sum (eq-ch05-annuity),
and the present-value factor of a far-future cost (eq-ch05-pv)."""
from __future__ import annotations

from common import model
from homayoun.report import Report

RATES = [0.0, 0.04, 0.08, 0.12]
YEARS = [15, 20, 40]


# [start: solve]
def solve():
    crf = [[model.crf(r, n) for n in YEARS] for r in RATES]
    direct = sum(1.0 / 1.08 ** t for t in range(1, 21))
    formula = model.annuity_factor(0.08, 20)
    pv40 = [model.present_value(1.0, r, 40) for r in (0.02, 0.04, 0.08)]
    return crf, direct, formula, pv40
# [end: solve]


def main():
    crf, direct, formula, pv40 = solve()
    r = Report()
    r.line("Capital recovery factor CRF(r, n), per year")
    r.table(["rate"] + [f"n = {n}" for n in YEARS],
            [[f"{RATES[i]:.2f}"] + crf[i] for i in range(len(RATES))],
            ["s", ".5f", ".5f", ".5f"])
    r.line()
    r.kv("annuity factor 8 %, 20 a, direct sum", direct, ".5f")
    r.kv("annuity factor 8 %, 20 a, formula", formula, ".5f")
    r.kv("1 / annuity factor", 1.0 / formula, ".5f")
    r.line()
    r.line("Present value of 1 paid in year 40")
    r.table(["rate", "PV factor"],
            [[f"{x:.2f}", v] for x, v in zip((0.02, 0.04, 0.08), pv40)],
            ["s", ".4f"])
    r.save("companion/ch05/expected/money.txt")


if __name__ == "__main__":
    main()
