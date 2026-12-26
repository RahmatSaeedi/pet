"""Lesson e-weights: power iteration on two 3 x 3 pairwise-comparison
matrices - a perfectly consistent one built from weights (0.5, 0.3, 0.2)
and the same with one judgment changed (criterion 1 over 3: 2.5 -> 4)
(eq-ch05-power, eq-ch05-ci). Pure arithmetic example, no facility data."""
from __future__ import annotations

import numpy as np

from common import data, model
from homayoun.report import Report

W0 = np.array([0.5, 0.3, 0.2])


# [start: solve]
def solve():
    good = np.outer(W0, 1.0 / W0)                      # J_jk = w_j / w_k
    bad = good.copy()
    bad[0, 2], bad[2, 0] = 4.0, 0.25
    res = {}
    for name, a in (("consistent", good), ("changed", bad)):
        steps = model.power_iteration(a, 8)
        w, mu, ci = model.ahp_weights(a)
        res[name] = (a, steps, w, mu, ci)
    return res
# [end: solve]


def main():
    res = solve()
    r = Report()
    for name, (a, steps, w, mu, ci) in res.items():
        r.line(f"{name} matrix, rows: " + "; ".join(
            " ".join(f"{v:.3g}" for v in row) for row in a))
        r.table(["step", "w1", "w2", "w3", "mu estimate"],
                [[k + 1, *x, m] for k, (x, m) in enumerate(steps) if k in (0, 1, 2, 7)],
                ["d", ".4f", ".4f", ".4f", ".4f"])
        r.kv("eigen solver: weights", " ".join(f"{v:.4f}" for v in w))
        r.kv("mu_max, CI", f"{mu:.4f}, {ci:.4f}")
        ri = data.reg("ahp.random_index_3")
        r.kv(f"CR with RI(3) = {ri:g}", ci / ri, ".4f")
        r.line()
    r.save("companion/ch05/expected/ahp_small.txt")


if __name__ == "__main__":
    main()
