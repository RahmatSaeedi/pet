"""Lesson 12-f: the prompt-jump approximation (PJA).

Steps of -10 ... +0.9 $ in the HRR: the jump ratio beta/(beta - rho), the
exact power after the fast transient (t = 5/|omega_7|), and the PJA
solution against the exact one at 0.1, 1 and 10 s. Also the error of the
PJA stable period, from the reduced inhour equation with Lambda = 0.
"""
from __future__ import annotations

from common import beta_eff, hrr, model
from homayoun.report import Report

TIMES = [0.1, 1.0, 10.0]


# [start: solve]
def solve():
    k = hrr()
    k0 = model.make_set("pja", k.beta_i, k.lam, 1e-12)   # Lambda -> 0
    rows, errs = [], []
    for d in (-10.0, -1.0, -0.5, 0.1, 0.5, 0.9):
        rho = d * beta_eff()
        w, _ = model.step_residues(rho, k)
        t_fast = 5.0 / abs(w[-1])
        jump = model.prompt_jump_ratio(rho, k.beta)
        n_fast = float(model.step_exact(rho, k, [t_fast])[0])
        ex = model.step_exact(rho, k, TIMES)
        pj = model.pja_solve(model.step(rho), k, TIMES[-1], t_eval=TIMES).n
        rows.append((d, jump, t_fast * 1e3, n_fast))
        errs.append((d, *(pj / ex - 1.0),
                     model.stable_period(rho, k0)
                     / model.stable_period(rho, k) - 1))
    return rows, errs
# [end: solve]


def main():
    rows, errs = solve()
    r = Report()
    r.line("HRR steps: jump ratio and exact power after the prompt transient")
    r.table(["rho $", "beta/(beta-rho)", "t = 5/|w7| ms", "exact n(t)"], rows,
            [".1f", ".5f", ".3f", ".5f"])
    r.line()
    r.line("PJA relative error of n(t) and of the stable period")
    r.table(["rho $", "0.1 s", "1 s", "10 s", "period"], errs,
            [".1f", ".2e", ".2e", ".2e", ".2e"])
    r.save("companion/ch12/expected/l_pja.txt")


if __name__ == "__main__":
    main()
