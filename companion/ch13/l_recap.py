"""Lesson 13-b-recap: the point-kinetics numbers this chapter needs.

The ANL six families of the LEU core (Ch 12 overlay) with the book's Lambda:
the dollar, the mean delay, the one-group decay constant, and for three
small steps the prompt-jump ratio, the stable period (largest inhour root)
and the one-group small-reactivity period.
"""
from __future__ import annotations

from common import kin, model
from homayoun.report import Report


# [start: solve]
def solve():
    k, pk = kin(), model.reference_kinetics()     # Ch 12 reference
    tbar = sum(b / l for b, l in zip(k.beta_i, k.lam))      # s
    lam1 = k.beta / tbar                                      # 1/s
    rows = []
    for rd in (0.05, 0.10, 0.20, 0.50):
        rho = rd * k.beta
        jump = k.beta / (k.beta - rho)
        T = pk.stable_period(rho, k)                          # s (Ch 12)
        T_small = (k.Lam + tbar) / rho                        # s
        rows.append((rd, rho * 1e5, jump, T, T_small))
    return k, tbar, lam1, rows
# [end: solve]


def main():
    k, tbar, lam1, rows = solve()
    rep = Report()
    rep.line("Point-kinetics constants of the HRR LEU core (ANL families)")
    rep.kv("beta (sum of six families)", k.beta, ".6f")
    rep.kv("1 dollar", k.beta * 1e5, ".1f", "pcm")
    rep.kv("Lambda", k.Lam * 1e6, ".2f", "us")
    rep.kv("beta/Lambda", k.beta / k.Lam, ".2f", "1/s")
    rep.kv("Lambda/beta", k.Lam / k.beta * 1e3, ".3f", "ms")
    rep.kv("sum beta_i/lambda_i", tbar, ".5f", "s")
    rep.kv("mean delay sum/beta", tbar / k.beta, ".3f", "s")
    rep.kv("one-group lambda = beta/sum", lam1, ".5f", "1/s")
    rep.line()
    rep.table(["step $", "rho pcm", "jump", "period T s", "small-rho T s"],
              [list(r) for r in rows], [".2f", ".2f", ".4f", ".3f", ".2f"])
    rep.save("companion/ch13/expected/l_recap.txt")


if __name__ == "__main__":
    main()
