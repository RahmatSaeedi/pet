"""Lesson 12-e: the seven roots of the inhour equation.

For the HRR data: the roots omega_j of rho(omega) = rho and the amplitudes
A_j of the exact step response n(t) = sum A_j exp(omega_j t) at +0.5 $ and
-0.5 $. The A_j must sum to one (n(0) = 1). Writes the inhour function
rho(omega) in dollars on the real axis between the poles for the figure.
"""
from __future__ import annotations

import numpy as np

from common import beta_eff, hrr, model
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    k = hrr()
    out = {}
    for d in (0.5, -0.5):
        w, A = model.step_residues(d * beta_eff(), k)
        out[d] = (w, A, float(A.sum()))
    return k, out
# [end: solve]


def curve(k):
    """rho(omega) / beta on a grid that skips the poles (NaN between)."""
    rows = []
    poles = np.sort(-k.l)
    grid = np.concatenate([np.linspace(-6.0, 1.0, 14001)])
    for w in grid:
        if np.min(np.abs(w - poles)) < 2e-4:
            rows.append([w, "nan"])          # break the line at a pole
            continue
        y = float(model.rho_of_omega(w, k)) / beta_eff()
        if abs(y) > 4.0:
            rows.append([w, "nan"])
        else:
            rows.append([w, y])
    return rows


def main():
    k, out = solve()
    r = Report()
    for d, (w, A, s) in out.items():
        r.line(f"HRR, step of {d:+.1f} $: inhour roots and amplitudes")
        r.table(["j", "omega_j 1/s", "period 1/omega s", "A_j"],
                [[j + 1, w[j], 1.0 / w[j], A[j]] for j in range(len(w))],
                ["d", ".5g", ".5g", ".5f"])
        r.kv("sum of A_j", s, ".12f")
        r.line()
    r.save("companion/ch12/expected/l_inhour_roots.txt")
    write_csv("diagrams/data/ch12-roots.csv", ["w", "rho"], curve(k))


if __name__ == "__main__":
    main()
