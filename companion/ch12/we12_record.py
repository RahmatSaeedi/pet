"""WE 12-12 (G): decision record - which kinetics data go to later chapters.

Collects the numbers that the record cites: the spread between the three
data sets (stable period at 0.5 $ in each set's own dollars and at
363.8 pcm; reactivity for a 10 s period; asymptotic period after -10 $),
the beta_eff estimate of WE 12-9 against ANL, and the sensitivity of the
benchmark fast-ramp peak (WE 12-6 numbers are not recomputed here).
"""
from __future__ import annotations

from common import Lam_hrr, beta_eff, model, sets
from homayoun.report import Report
import we9_beta_eff


# [start: solve]
def solve():
    rows = []
    rho_book = 0.5 * beta_eff()
    for k in sets():
        rows.append((k.name, model.stable_period(0.5 * k.beta, k),
                     model.stable_period(rho_book, k),
                     model.rho_from_period(10.0, k) * 1e5,
                     -1.0 / model.inhour_roots(-10.0 * k.beta, k)[0]))
    spread = [max(r[i] for r in rows) / min(r[i] for r in rows) - 1.0
              for i in range(1, 5)]
    est = we9_beta_eff.solve()
    return rows, spread, est[3] / est[4] - 1.0
# [end: solve]


def main():
    rows, spread, dbeta = solve()
    r = Report()
    r.line(f"Data-set comparison for the decision record (Lambda = {Lam_hrr() * 1e6:.2f} us)")
    r.table(["set", "T(0.5 own$)", "T(363.8pcm)", "rho(10 s) pcm",
             "-T(-10$) s"], rows, ["s", ".4g", ".4g", ".2f", ".2f"])
    r.table(["quantity", "max/min - 1"],
            [["T at 0.5 own $", spread[0]], ["T at 363.8 pcm", spread[1]],
             ["rho for T = 10 s", spread[2]], ["asymptotic -10 $ period", spread[3]]],
            ["s", ".3f"])
    r.kv("beta_eff estimate / ANL - 1", dbeta, ".3f")
    k = sets()[0]
    up = model.make_set("b", k.b * (1.0 + dbeta), k.l, k.Lam)
    rho = 0.5 * beta_eff()
    r.kv("T(363.8 pcm) if beta_eff is that much larger", model.stable_period(rho, up), ".3f", "s")
    r.kv("change of the period", model.stable_period(rho, up)
         / model.stable_period(rho, k) - 1.0, "+.3f")
    r.save("companion/ch12/expected/we12_record.txt")


if __name__ == "__main__":
    main()
