"""Lesson 12-c: the dollar, the cent, pcm and the inhour.

The book's dollar is the HRR beta_eff (TECDOC-643, the value Ch 11 uses).
For the three data sets: pcm per dollar, the inhour unit (reactivity that
gives a one-hour stable period) in pcm and cents, and what a fixed 100 pcm
means in dollars and in stable period for each set.
"""
from __future__ import annotations

from common import beta_eff, model, sets
from homayoun.report import Report


# [start: solve]
def solve(rho_pcm=100.0):
    rows = []
    for k in sets():
        ih = model.inhour_unit(k)
        rho = rho_pcm * 1e-5
        rows.append((k.name, k.beta * 1e5, ih * 1e5, 100 * ih / k.beta,
                     rho / k.beta, model.stable_period(rho, k)))
    return beta_eff(), rows
# [end: solve]


def main():
    b, rows = solve()
    r = Report()
    r.line("Book convention: 1 $ = beta_eff of the HRR (TECDOC-643)")
    r.kv("1 $", b * 1e5, ".1f", "pcm")
    r.kv("1 cent", b * 1e3, ".3f", "pcm")
    r.kv("1 pcm", 1e-3 / b, ".4f", "cent")
    r.line()
    r.table(["set", "pcm/$", "inhour pcm", "inhour c", "100pcm in $", "T(100pcm) s"],
            rows, ["s", ".1f", ".3f", ".3f", ".4f", ".2f"])
    r.save("companion/ch12/expected/l_units.txt")


if __name__ == "__main__":
    main()
