"""Chapter 2 lesson (sec-ch02-c-deadtime): paralyzable and non-paralyzable
dead time for the singles of the teaching scanner HS-1 (A-020).
"""
from __future__ import annotations

import math

import inputs
import model
from homayoun.report import Report

CONC = [1, 5, 10, 20, 30, 40, 60]          # phantom kBq/mL


# [start: solve]
def solve():
    sc = inputs.scanner_hs1()
    rows = []
    for a in CONC:
        n = sc.singles * a                         # true singles, cps
        m_par = model.paralyzable(n, sc.dead_s)
        m_non = model.nonparalyzable(n, sc.dead_s)
        live = m_par / n                           # per photon
        rows.append((a, n / 1e6, m_par / 1e6, m_non / 1e6, live, live ** 2))
    n_max = 1.0 / sc.dead_s                        # paralyzable maximum
    return sc, rows, n_max
# [end: solve]


def two_roots(n_obs: float, tau: float):
    """The two true rates that give the same observed rate in the
    paralyzable model (bisection on each side of n = 1/tau)."""
    def bis(lo, hi):
        f = lambda n: model.paralyzable(n, tau) - n_obs     # noqa: E731
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if (f(lo) < 0) == (f(mid) < 0):
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    return bis(0.0, 1.0 / tau), bis(1.0 / tau, 50.0 / tau)


def correct(n_obs: float, tau: float, steps: int = 4):
    """The usual correction by repetition: n <- n_obs * exp(n * tau). It finds
    the low root, whatever the true rate was."""
    n, out = n_obs, [n_obs]
    for _ in range(steps):
        n = n_obs * math.exp(n * tau)
        out.append(n)
    return out


def main():
    sc, rows, n_max = solve()
    r = Report()
    r.kv("dead time tau_d (HS-1)", sc.dead_s * 1e9, ".0f", "ns")
    r.kv("singles per kBq/mL", sc.singles / 1e6, ".2f", "Mcps")
    r.line()
    r.table(["a kBq/mL", "n Mcps", "m par", "m non", "L", "L^2"],
            [list(x) for x in rows], ["d", ".1f", ".1f", ".1f", ".3f", ".3f"])
    r.line()
    r.kv("paralyzable maximum at n = 1/tau", n_max / 1e6, ".1f", "Mcps")
    r.kv("observed maximum n/e", n_max / math.e / 1e6, ".1f", "Mcps")
    r.kv("concentration of that maximum", n_max / sc.singles, ".1f", "kBq/mL")
    lo, hi = two_roots(20e6, sc.dead_s)
    r.kv("n_obs = 20 Mcps: true rate, low", lo / 1e6, ".1f", "Mcps")
    r.kv("n_obs = 20 Mcps: true rate, high", hi / 1e6, ".1f", "Mcps")
    r.line("repeated correction from 20 Mcps: "
           + ", ".join(f"{n / 1e6:.1f}" for n in correct(20e6, sc.dead_s)))
    r.save("companion/ch02/expected/deadtime.txt")


if __name__ == "__main__":
    main()
