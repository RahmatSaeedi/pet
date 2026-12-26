"""Lesson 11-d (units): reactivity in Delta k/k, pcm, dollars and cents.

Uses the ANL kinetics values of the register and the ANL rod worths of
TECDOC-643 to show the conversions and the difference between delta-k
and delta-rho for a large change.
"""
from __future__ import annotations

from common import R, model
from homayoun.report import Report


# [start: solve]
def solve():
    beta = R("hrr.beta_eff")
    k0, k1 = R("hrr_safety11.rods_bol_keff")[:2]
    drho = model.rho(k1) - model.rho(k0)
    dk = k1 - k0
    pct = R("hrr_safety11.rods_bol_drho_pct")[0]
    dol = R("hrr_safety11.rods_bol_dollars")[0]
    return beta, k0, k1, drho, dk, pct, dol
# [end: solve]


def main():
    beta, k0, k1, drho, dk, pct, dol = solve()
    r = Report()
    r.kv("beta_eff (ANL, LEU)", beta, ".6f")
    r.kv("one dollar", model.pcm(beta), ".1f", "pcm")
    r.kv("one cent", model.pcm(beta) / 100, ".3f", "pcm")
    r.kv("one pcm", 1e-5 / beta * 100, ".4f", "cents")
    r.line()
    r.line("Four Ag-In-Cd rods, LEU BOL (ANL diffusion, TECDOC-643):")
    r.kv("k without / with rods", f"{k0:.5f} / {k1:.5f}")
    r.kv("delta rho = 1/k0 - 1/k1", drho, ".5f")
    r.kv("delta k = k1 - k0", dk, ".5f")
    r.kv("delta rho in dollars", drho / beta, ".2f", "$")
    r.kv("ANL printed (% and $)", f"{pct:.2f} %, {dol:.2f} $")
    r.save("companion/ch11/expected/l_units.txt")


if __name__ == "__main__":
    main()
