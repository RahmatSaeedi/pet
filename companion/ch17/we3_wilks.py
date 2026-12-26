"""WE 17-3 (A): Wilks sample sizes for 95/95 statements, first and second
order, one- and two-sided, and for several outputs (Guba, Makai and Pal
2003: p outputs at first order need the same N as one output at order p).

Output: expected/we3_wilks.txt."""
from __future__ import annotations

import common  # noqa: F401  (puts companion/ on sys.path)
import model
from homayoun.report import Report


# [start: solve]
def solve(gamma: float = 0.95, beta: float = 0.95):
    one = {m: model.wilks_n(gamma, beta, m) for m in (1, 2)}
    two = {m: model.wilks_n(gamma, beta, m, True) for m in (1, 2)}
    multi = {p: model.wilks_n(gamma, beta, p) for p in (1, 2, 3)}
    near = [[N, model.coverage_conf(N, gamma, 1),
             model.coverage_conf(N, gamma, 2),
             model.coverage_conf_two_sided(N, gamma, 1)]
            for N in (58, 59, 92, 93, 123, 124, 152, 153)]
    return one, two, multi, near
# [end: solve]


def main():
    one, two, multi, near = solve()
    r = Report()
    r.line("95/95 Wilks sample sizes:")
    r.table(["statement", "order m", "N"],
            [["one-sided upper", 1, one[1]], ["one-sided upper", 2, one[2]],
             ["two-sided", 1, two[1]], ["two-sided", 2, two[2]]],
            ["s", "d", "d"])
    r.line("several outputs, one-sided, first order (= order p):")
    r.table(["outputs p", "N"], [[p, n] for p, n in multi.items()], ["d", "d"])
    r.line("confidence reached near the thresholds:")
    r.table(["N", "1-s m=1", "1-s m=2", "2-s m=1"], near, ["d", ".4f", ".4f", ".4f"])
    r.kv("closed form first order", model.wilks_first_order_closed(0.95, 0.95), ".3f")
    r.save("companion/ch17/expected/we3_wilks.txt")


if __name__ == "__main__":
    main()
