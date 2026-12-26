"""WE 7-8 (N): Monte Carlo random walk of one-speed neutrons with
isotropic scattering in an infinite medium. Checks <r^2> = 6 L^2 (exact for
this model with D = 1/(3 Sigma_t)) and compares the fraction absorbed
beyond r with the diffusion kernel (1 + r/L) exp(-r/L)."""
from __future__ import annotations

import math

import numpy as np

from common import ex, model, moderator, one_speed_transport
from homayoun.report import Report


# [start: solve]
def walk(st, sa, n, rng):
    """Absorption points of n neutrons born at the origin."""
    pos = np.zeros((n, 3))
    alive = np.arange(n)
    coll = np.zeros(n)
    while alive.size:
        mu = rng.uniform(-1, 1, alive.size)
        ph = rng.uniform(0, 2 * math.pi, alive.size)
        s = np.sqrt(1 - mu * mu)
        step = rng.exponential(1 / st, alive.size)
        pos[alive] += step[:, None] * np.c_[s * np.cos(ph), s * np.sin(ph), mu]
        coll[alive] += 1
        absorbed = rng.uniform(size=alive.size) < sa / st
        alive = alive[~absorbed]
    return np.sum(pos * pos, axis=1), coll


def solve():
    p = ex("mc_walk")
    rng = np.random.default_rng(p["seed"])
    out = []
    for name in ("H2O", "Be"):
        m = one_speed_transport(name)
        sa = m["st"] - m["ss"]
        r2, coll = walk(m["st"], sa, p["histories"], rng)
        ell = math.sqrt(1 / (3 * m["st"]) / sa)
        mean, err = r2.mean(), r2.std(ddof=1) / math.sqrt(r2.size)
        r = np.sqrt(r2)
        beyond = [(u, (r > u * ell).mean(),
                   model.absorbed_beyond(u * ell, ell))
                  for u in (1.0, 2.0, 3.0)]
        out.append((name, ell, mean, err, model.mean_square_distance(ell),
                    coll.mean(), m["st"] / sa, beyond))
    return p["histories"], out
# [end: solve]


def main():
    n, out = solve()
    r = Report()
    r.kv("histories per medium", n, "d")
    r.line()
    r.table(["medium", "L cm", "<r2> MC", "std err", "6 L2", "coll MC",
             "St/Sa"], [list(x[:7]) for x in out],
            ["s", ".3f", ".1f", ".1f", ".1f", ".1f", ".1f"])
    r.line()
    r.line("Fraction absorbed beyond r = u L: Monte Carlo vs diffusion kernel")
    rows = [[x[0], u, mc, dk] for x in out for u, mc, dk in x[7]]
    r.table(["medium", "u", "MC", "(1+u) e^-u"], rows, ["s", ".0f", ".4f", ".4f"])
    r.save("companion/ch07/expected/we8_mc_walk.txt")


if __name__ == "__main__":
    main()
