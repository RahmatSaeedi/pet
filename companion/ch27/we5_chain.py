"""WE 27-5 (A): why I-131 differs from Mo-99 - build-up and ingrowth after EOB."""
from __future__ import annotations

import numpy as np

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    f = 1.0e15
    rows = []
    for t_d in (1.0, 3.0, 5.0, 7.0):
        t = t_d * 86400.0
        row = [t_d]
        for kind, nuc in (("mo99", "Mo-99"), ("i131", "I-131")):
            n = model.chain_atoms(kind, f, t)[-1]
            lm = model.lam(nuc)
            sat = model.saturation_fraction(lm, t)
            ideal = f * model.yield_cum(nuc) * sat / lm
            row += [n * model.lam(nuc) / c.CI, (n / ideal - 1) * 100]
        rows.append(row)
    # after EOB of a 5 d irradiation: free decay of the chain
    t_irr = 5 * 86400.0
    n_eob = model.chain_atoms("i131", f, t_irr)
    post = []
    for h in (0, 6, 12, 24, 48, 72, 120):
        n = model.chain_decay("i131", n_eob, h * 3600.0)
        post.append((h, n[-1] * model.lam("I-131") / c.CI, n[-1] / n_eob[-1]))
    best = max(post, key=lambda x: x[1])
    # the same for a fine grid
    grid = np.arange(0.0, 200.0, 0.25)
    vals = [model.chain_decay("i131", n_eob, g * 3600.0)[-1] for g in grid]
    i = int(np.argmax(vals))
    return rows, post, grid[i], vals[i] * model.lam("I-131") / c.CI, n_eob
# [end: solve]


def main():
    rows, post, t_best, a_best, n_eob = solve()
    r = Report()
    r.line("WE 27-5: chain build-up, F = 1e15 fissions/s (U-235)")
    r.table(["T d", "Mo-99 Ci", "dev %", "I-131 Ci", "dev %"],
            [list(x) for x in rows], [".0f", ".1f", "+.3f", ".1f", "+.2f"])
    r.line("dev = atoms present against the cumulative-yield value, in %")
    r.line("on the cumulative-yield base")
    r.line()
    r.line("I-131 after the end of a 5 d irradiation (free decay of the chain)")
    r.table(["h after EOB", "I-131 Ci", "ratio to EOB"], [list(x) for x in post],
            [".0f", ".1f", ".4f"])
    r.kv("maximum I-131 after EOB at", t_best, ".2f", "h")
    r.kv("activity there", a_best, ".1f", "Ci")
    r.save("companion/ch27/expected/we5_chain.txt")


if __name__ == "__main__":
    main()
