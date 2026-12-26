"""Lesson 12-h: negative steps and the longest-lived precursor.

Negative steps of -0.1 ... -30 $ (A-221) in the HRR: the prompt drop, the
power at 10, 60 and 300 s, the instantaneous period -n/(dn/dt) at 300 s
and the share of group 1 in the delayed-neutron source at 300 s. However
large the negative step, the asymptotic period cannot become shorter in
magnitude than 1/lambda_1. Writes n(t) for the figure
(diagrams/data/ch12-negative.csv).
"""
from __future__ import annotations

import numpy as np

from common import beta_eff, data, hrr, model
from homayoun.report import Report, write_csv

TIMES = [10.0, 60.0, 300.0]


# [start: solve]
def solve():
    k = hrr()
    rows = []
    for d in data.reg("ch12.negative_steps_dollar"):
        rho = d * beta_eff()
        w, A = model.step_residues(rho, k)
        n = model.step_exact(rho, k, TIMES)
        dn = float(np.sum(A * w * np.exp(w * TIMES[-1])))
        s = model.solve(model.step(rho), k, TIMES[-1], t_eval=[TIMES[-1]])
        src = k.l * s.c[:, -1]
        rows.append((d, model.prompt_jump_ratio(rho, k.beta), *n,
                     -n[-1] / dn, -1.0 / w[0], src[0] / src.sum()))
    return k, rows, 1.0 / k.l[0]
# [end: solve]


def main():
    k, rows, tau1 = solve()
    r = Report()
    r.line("HRR negative steps from critical (n0 = 1)")
    r.table(["rho $", "jump", "n(10 s)", "n(60 s)", "n(300 s)", "-T300",
             "-T_inf", "grp1"], rows,
            [".1f", ".4f", ".3e", ".3e", ".3e", ".2f", ".2f", ".3f"])
    r.line("-T300: instantaneous -n/(dn/dt) at 300 s; -T_inf = -1/omega_1;")
    r.line("grp1: share of family 1 in the delayed source at 300 s")
    r.kv("1 / lambda_1 (longest-lived family)", tau1, ".2f", "s")
    r.save("companion/ch12/expected/l_negative.txt")
    t = np.linspace(0.0, 600.0, 601)
    cols = [model.step_exact(d * beta_eff(), k, t) for d in (-1.0, -3.0, -10.0)]
    w1 = model.inhour_roots(-10.0 * beta_eff(), k)[0]
    asym = cols[-1][300] * np.exp(w1 * (t - 300.0))
    write_csv("diagrams/data/ch12-negative.csv", ["t", "m1", "m3", "m10", "asym"],
              [[t[j], cols[0][j], cols[1][j], cols[2][j], asym[j]]
               for j in range(len(t))])


if __name__ == "__main__":
    main()
