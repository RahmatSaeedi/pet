"""WE 12-2 (A): prompt jump and prompt drop.

HRR steps of +0.5 $ and -0.5 $ (and +0.9 $, -3 $ for contrast) from
critical: the prompt-jump formula beta/(beta - rho), the time constant of
the prompt transient Lambda/(beta - rho), and the exact six-group power at
1, 3 and 5 time constants and at 1 s. Writes the early n(t) for a figure.
"""
from __future__ import annotations

import numpy as np

from common import beta_eff, hrr, model
from homayoun.report import Report, write_csv

STEPS = (0.5, -0.5, 0.9, -3.0)


# [start: solve]
def solve():
    k = hrr()
    rows = []
    for d in STEPS:
        rho = d * beta_eff()
        jump = model.prompt_jump_ratio(rho, k.beta)
        tau = k.Lam / (k.beta - rho)                 # prompt time constant
        n = model.step_exact(rho, k, [tau, 3 * tau, 5 * tau, 1.0])
        w, _ = model.step_residues(rho, k)
        rows.append((d, jump, tau * 1e3, -1e3 / w[-1], *n))
    return k, rows
# [end: solve]


def main():
    k, rows = solve()
    r = Report()
    r.line("HRR steps: prompt jump/drop (formula) and exact power")
    r.table(["rho $", "jump", "tau ms", "-1/w7 ms", "n(tau)", "n(3tau)",
             "n(5tau)", "n(1 s)"], rows,
            [".1f", ".4f", ".3f", ".3f", ".4f", ".4f", ".4f", ".4f"])
    r.line("tau = Lambda/(beta - rho); w7 = most negative inhour root")
    r.save("companion/ch12/expected/we2_jump.txt")
    t = np.linspace(0.0, 0.2, 401)
    write_csv("diagrams/data/ch12-jump.csv", ["t", "p05", "m05"],
              [[t[j] * 1e3, a, b] for j, (a, b) in enumerate(zip(
                  model.step_exact(0.5 * beta_eff(), k, t),
                  model.step_exact(-0.5 * beta_eff(), k, t)))])


if __name__ == "__main__":
    main()
