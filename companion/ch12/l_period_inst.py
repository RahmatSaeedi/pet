"""Lesson 12-f (period): the instantaneous period T(t) = n/(dn/dt) after a
+0.5 $ step in the HRR, from the exact seven-mode solution
n = sum A_j exp(w_j t), dn/dt = sum A_j w_j exp(w_j t).
"""
from __future__ import annotations

import numpy as np

from common import beta_eff, hrr, model
from homayoun.report import Report

TIMES = (0.0, 0.01, 0.05, 1.0, 10.0, 30.0, 60.0)


# [start: solve]
def solve():
    k = hrr()
    w, A = model.step_residues(0.5 * beta_eff(), k)
    rows = []
    for t in TIMES:
        n = float(np.sum(A * np.exp(w * t)))
        dn = float(np.sum(A * w * np.exp(w * t)))
        rows.append((t, n, dn, n / dn))
    return 1.0 / w[0], rows
# [end: solve]


def main():
    T, rows = solve()
    r = Report()
    r.line("HRR, +0.5 $ step: instantaneous period T(t) = n/(dn/dt)")
    r.table(["t s", "n", "dn/dt 1/s", "T(t) s"], rows,
            [".2f", ".5g", ".5g", ".5g"])
    r.kv("stable period 1/omega_1", T, ".5g", "s")
    r.save("companion/ch12/expected/l_period_inst.txt")


if __name__ == "__main__":
    main()
