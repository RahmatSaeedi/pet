"""Lesson 12-h: point kinetics with an external neutron source.

With a source term q = Lambda S (power units) a subcritical core settles at
n_eq = q/(-rho). The teaching source (A-226) gives 1 mW at -1 $. Results:
equilibrium powers; the time to come within 1 % of the new equilibrium
after a subcritical step (-1 $ -> -0.5 $ and -1 $ -> -0.1 $); and the decay
from 10 MW after an instantaneous -10 $ step down to the source level.
"""
from __future__ import annotations

import math

import numpy as np

from common import beta_eff, data, hrr, model
from homayoun.report import Report


def approach(k, q, d0, d1, t_end):
    rho0, rho1 = d0 * beta_eff(), d1 * beta_eff()
    n0 = model.source_equilibrium(q, rho0)
    y0 = np.concatenate([[n0], k.b * n0 / k.l])
    t = np.linspace(0.0, t_end, 20001)
    s = model.solve(model.step(rho1), k, t_end, t_eval=t, y0=y0, source=q,
                    rtol=1e-10, atol=1e-20)
    n1 = model.source_equilibrium(q, rho1)
    off = np.abs(s.n / n1 - 1.0) > 0.01
    t99 = float(t[np.nonzero(off)[0][-1] + 1]) if off.any() else 0.0
    return n0, n1, t99, -1.0 / model.inhour_roots(rho1, k)[0]


def shares(d0, d1):
    """How the distance to the new equilibrium splits among the seven terms,
    as fractions of the new equilibrium power: list of (tau_j, share_j)."""
    k = hrr()
    rho0, rho1 = d0 * beta_eff(), d1 * beta_eff()
    ratio = rho1 / rho0                          # n0 / n1, since n_eq ~ 1/|rho|
    dy = (ratio - 1.0) * np.concatenate([[1.0], k.b / k.l])
    w, v = np.linalg.eig(model.matrix(rho1, k))
    c = np.linalg.solve(v, dy)
    order = np.argsort(-w.real)
    return [(-1.0 / w.real[j], -(c[j] * v[0, j]).real) for j in order]


# [start: solve]
def solve():
    k = hrr()
    q = data.reg("ch12.source_floor_W") * 1.0 * beta_eff()   # n_eq(-1 $) = floor
    eq = [(d, model.source_equilibrium(q, d * beta_eff()))
          for d in (-10.0, -3.0, -1.0, -0.5, -0.1, -0.01)]
    app = [(d0, d1, *approach(k, q, d0, d1, 4000.0))
           for d0, d1 in ((-1.0, -0.5), (-1.0, -0.1))]
    # 10 MW critical, instantaneous -10 $ step, source present
    p0 = float(data.reg("hrr.power")) * 1e6
    rho = -10.0 * beta_eff()
    t = np.array([60.0, 300.0, 600.0, 1200.0, 2400.0])
    s = model.solve(model.step(rho), k, t[-1], t_eval=t,
                    y0=model.equilibrium(k, p0), source=q, rtol=1e-10, atol=1e-16)
    return q, eq, app, list(zip(t, s.n)), model.source_equilibrium(q, rho)
# [end: solve]


def main():
    q, eq, app, dec, floor = solve()
    r = Report()
    r.kv("source term q = Lambda S", q, ".4e", "W")
    r.table(["rho $", "n_eq W"], eq, [".2f", ".4e"])
    r.line()
    r.line("Subcritical step with the source: approach to the new level")
    r.table(["from $", "to $", "n before W", "n after W", "t(1 %) s", "-1/w1 s"],
            app, [".2f", ".2f", ".4e", ".4e", ".0f", ".1f"])
    r.line()
    r.line("Upper estimate of the waiting time: the whole distance after the jump")
    r.line("in the slowest term, t = tau ln(distance/0.01)")
    rows = []
    for d0, d1, n0, n1, t99, tau in app:
        jump = (1.0 - d0) / (1.0 - d1) * n0 / n1        # level after the jump / new level
        rows.append((d0, d1, (1.0 - d0) / (1.0 - d1), 1.0 - jump, tau,
                     tau * math.log((1.0 - jump) / 0.01), t99))
    r.table(["from $", "to $", "jump ratio", "distance", "tau s", "estimate s", "full s"],
            rows, [".2f", ".2f", ".3f", ".3f", ".1f", ".0f", ".0f"])
    r.line()
    r.line("The same distance, term by term (share of the new equilibrium power);")
    r.line("the last term is the prompt jump")
    for d0, d1 in ((-1.0, -0.5), (-1.0, -0.1)):
        parts = shares(d0, d1)
        r.table([f"{d0} -> {d1} $: tau s", "share"], parts, [".3g", ".3f"])
        r.kv("sum of the shares = 1 - n0/n1", sum(p[1] for p in parts), ".3f")
        tau, a = parts[0]
        r.kv("slowest term alone reaches 1 % at", tau * math.log(a / 0.01), ".0f", "s")
    r.line()
    r.line("10 MW, instantaneous -10 $ step, source present")
    r.table(["t s", "P W"], dec, [".0f", ".4e"])
    r.kv("source level at -10 $", floor, ".4e", "W")
    r.save("companion/ch12/expected/l_source.txt")


if __name__ == "__main__":
    main()
