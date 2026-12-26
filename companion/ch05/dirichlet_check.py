"""Lesson e-sensitivity: mean and standard deviation of Dirichlet weights,
quoted formula sqrt(w (1 - w) / (c + 1)) against 20 000 samples."""
from __future__ import annotations

import numpy as np

from common import data, model
from homayoun.report import Report


# [start: solve]
def solve(c: float, n: int = 20000, seed: int = 3):
    w = np.array(data.reg("mcda.weights"))
    rng = np.random.default_rng(seed)
    smp = rng.dirichlet(w * c, n)
    mean, sd = model.dirichlet_moments(w, c)
    return w, smp.mean(axis=0), smp.std(axis=0), sd, smp.sum(axis=1)
# [end: solve]


def main():
    r = Report()
    crit = data.reg("mcda.criteria")
    for c in (50.0, 10.0):
        w, m, s, sd, tot = solve(c)
        r.line(f"concentration kappa = {c:g}; 20000 samples")
        r.table(["criterion", "w", "sample mean", "sample sd", "formula sd"],
                [[crit[j], w[j], m[j], s[j], sd[j]] for j in range(len(w))],
                ["s", ".2f", ".4f", ".4f", ".4f"])
        r.kv("largest |sum of weights - 1|", float(np.max(np.abs(tot - 1))), ".1e")
        r.line()
    r.save("companion/ch05/expected/dirichlet_check.txt")


if __name__ == "__main__":
    main()
