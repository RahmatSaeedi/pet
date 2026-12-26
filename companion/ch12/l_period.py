"""Lesson 12-e: stable period against reactivity (HRR data).

For a grid of positive steps (A-221): the exact stable period from the
inhour equation, the small-reactivity limit (Lambda + sum beta_i/lam_i)/rho,
the prompt-critical limit Lambda/(rho - beta), and the doubling time.
"""
from __future__ import annotations

import math

from common import beta_eff, data, hrr, model
from homayoun.report import Report


# [start: solve]
def solve():
    k = hrr()
    rows = []
    for d in data.reg("ch12.rho_grid_dollar"):
        rho = d * beta_eff()
        T = model.stable_period(rho, k)
        Ts = model.period_small_rho(rho, k)
        Tp = model.period_prompt(rho, k) if rho > k.beta else "-"
        rows.append((d, T, model.doubling_time(T), Ts, Tp))
    T_pc = model.stable_period(k.beta, k)          # exactly prompt critical
    return k, rows, T_pc, math.sqrt(k.Lam / float((k.b * k.l).sum()))
# [end: solve]


def main():
    k, rows, T_pc, T_sqrt = solve()
    r = Report()
    r.line("HRR (ANL LEU data): stable period T and doubling time T_d")
    r.table(["rho $", "T s", "T_d s", "small-rho s", "prompt s"], rows,
            [".2f", ".5g", ".5g", ".5g", ".4g"])
    r.line("small-rho: (Lambda + sum b_i/l_i)/rho; prompt: Lambda/(rho-beta)")
    r.line()
    r.kv("period at exactly prompt critical", T_pc * 1e3, ".2f", "ms")
    r.kv("estimate sqrt(Lambda/sum b_i l_i)", T_sqrt * 1e3, ".2f", "ms")
    r.save("companion/ch12/expected/l_period.txt")


if __name__ == "__main__":
    main()
