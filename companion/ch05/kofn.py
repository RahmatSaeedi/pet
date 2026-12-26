"""Lesson d-parallel: number of working sources out of three independent
regional suppliers (binomial), and k-of-n availability (eq-ch05-kofn)."""
from __future__ import annotations

from common import data, model
from homayoun.report import Report


# [start: solve]
def solve(n: int = 3):
    a = data.reg("reliability.daily_availability")["regional_supplier"]
    pmf = [model.binomial_pmf(n, j, a) for j in range(n + 1)]
    kofn = [model.k_of_n(a, n, k) for k in range(1, n + 1)]
    return a, pmf, kofn
# [end: solve]


def main():
    a, pmf, kofn = solve()
    r = Report()
    r.line(f"Three independent suppliers, each available {a:.2f} per day")
    r.table(["working j", "P(exactly j)"], [[j, p] for j, p in enumerate(pmf)],
            ["d", ".6f"])
    r.kv("sum of probabilities", sum(pmf), ".6f")
    r.line()
    r.table(["need k of 3", "P(at least k)"],
            [[k + 1, p] for k, p in enumerate(kofn)], ["d", ".6f"])
    r.save("companion/ch05/expected/kofn.txt")


if __name__ == "__main__":
    main()
