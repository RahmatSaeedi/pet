"""Lesson 12-b: why delayed neutrons make a reactor controllable.

For a small reactivity rho = 0.1 $ (HRR) compare: (1) a reactor with
prompt neutrons only, n ~ exp(rho t / Lambda); (2) the "average
generation time" estimate T = (Lambda + sum beta_i/lambda_i)/rho; (3) the
exact stable period from the inhour equation. Also the power ratio after
one second for each.
"""
from __future__ import annotations

import math

from common import beta_eff, hrr, model
from homayoun.report import Report


# [start: solve]
def solve(rho_dollar=0.1):
    k = hrr()
    rho = rho_dollar * beta_eff()
    T_prompt = k.Lam / rho                     # prompt neutrons only
    l_eff = model.effective_lifetime(k)        # Lambda + sum beta_i/lam_i
    T_avg = l_eff / rho
    T_exact = model.stable_period(rho, k)
    return dict(k=k, rho=rho, T_prompt=T_prompt, l_eff=l_eff, T_avg=T_avg,
                T_exact=T_exact, ratio=l_eff / k.Lam)
# [end: solve]


def grow(T, t=1.0):
    x = t / T
    return f"e^{x:.4g}" if x > 700 else format(math.exp(x), ".4g")


def main():
    s = solve()
    r = Report()
    r.line("HRR, step of +0.1 $ (rho = %.3e)" % s["rho"])
    r.kv("Lambda", s["k"].Lam * 1e6, ".2f", "us")
    r.kv("sum beta_i / lambda_i", s["l_eff"] - s["k"].Lam, ".5f", "s")
    r.kv("average generation time l_eff", s["l_eff"], ".5f", "s")
    r.kv("l_eff / Lambda", s["ratio"], ".0f")
    r.line()
    r.table(["model", "period s", "n(1 s)/n0"],
            [["prompt neutrons only", s["T_prompt"], grow(s["T_prompt"])],
             ["average lifetime l_eff/rho", s["T_avg"], grow(s["T_avg"])],
             ["inhour (exact, asymptotic)", s["T_exact"], grow(s["T_exact"])]],
            ["s", ".4g", "s"])
    r.save("companion/ch12/expected/l_lifetime.txt")


if __name__ == "__main__":
    main()
