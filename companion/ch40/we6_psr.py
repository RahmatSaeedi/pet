"""WE 40-6: how the interval of the teaching model reacts to its inputs (A-793).
Output: expected/we6_psr.txt"""
import common as c
from common import Report, m


def main():
    p = c.reg("psr")
    R, a, lam = p["review_cost"], p["cost_per_change_year"], p["changes_per_year"]
    base = m.psr_optimum(R, a, lam)
    r = Report()
    r.line("WE 40-6: T* = sqrt(2R/(a lam))")
    # [start: solve]
    r.kv("base", base, ".2f")
    r.kv("review twice as expensive", m.psr_optimum(2 * R, a, lam), ".2f")
    r.kv("changes twice as frequent", m.psr_optimum(R, a, 2 * lam), ".2f")
    r.kv("both", m.psr_optimum(2 * R, a, 2 * lam), ".2f")
    for k in (0.5, 1.5, 2.0):
        r.kv(f"cost at {k} T* over the least cost", (k + 1 / k) / 2, ".3f")
    # [end: solve]
    r.save("companion/ch40/expected/we6_psr.txt")


if __name__ == "__main__":
    main()
