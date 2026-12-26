"""WE 4-13 (G): a decision record for the Ga-68 supply model that Chapter 4
hands to Chapter 5 (route selection).

The program collects, for each option, the numbers the record needs: cost
per patient (WE 4-12, best replacement interval), share of patients served
by the generator, generators bought per year, Ge-68 activity sent to waste
per year and its storage time (WE 4-11). Option D (cyclotron Ga-68) is not
computed here: Chapter 5 and Chapter 29 supply its numbers.
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model
from homayoun.report import Report
import we12_replacement

L_GE = inputs.lam_of("Ge-68", "d")


# [start: solve]
def solve():
    table, best = we12_replacement.solve()
    f = data.reg("chains04.storage_fraction")
    storage = model.storage_time([1.0, 1.0], [L_GE, L_GE], f) / 365.25
    sizes = {"1.85 GBq, 5 d/wk": data.reg("gen_ge68.a_cal_GBq"),
             "3.70 GBq, 2 d/wk": data.reg("gen_ge68.a_cal_large_GBq"),
             "3.70 GBq, 5 d/wk": data.reg("gen_ge68.a_cal_large_GBq")}
    rows = []
    for name, (t, x) in best.items():
        a0 = sizes[name]
        per_year = 12.0 / t
        waste = per_year * a0 * math.exp(-L_GE * t * 365.25 / 12)   # GBq/a
        served = we12_replacement.coverage(a0, int(name[10]), t)
        rows.append((name, t, x["per_patient"], per_year, waste, served))
    ext = data.reg("econ04.price_external_dose_EUR")
    return rows, ext, storage
# [end: solve]


def main():
    rows, ext, storage = solve()
    r = Report()
    r.line("Ga-68 supply options (teaching numbers, EUR illustrative):")
    r.line()
    r.table(["option", "T mo", "served %", "EUR/pt", "gen/a",
             "Ge-68 waste GBq/a"],
            [[n, t, s, c, g, w] for n, t, c, g, w, s in rows],
            ["s", "d", ".1f", ".0f", ".2f", ".2f"])
    r.kv("C: all doses bought, EUR/patient", ext, ".0f")
    r.kv("storage of a spent column to 1e-3", storage, ".1f", "a")
    r.save("companion/ch04/expected/we13_decision.txt")


if __name__ == "__main__":
    main()
