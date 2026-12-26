"""Lesson 13-f-linearize: how good is the linearised model?

Linear model x' = A x + b rho_ext around 10 MW (two-node, six families),
with b = [1/Lambda, 0, ...]; for a step the exact linear solution is
x(t) = A^-1 (exp(A t) - I) b rho. Compared with the nonlinear model for
steps of 0.01, 0.10 and 0.50 $.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import expm

from common import feedback, kin, model, solver_opts, thermal
from homayoun.report import Report


def linear_step(A, k, rho, t):
    b = np.zeros(A.shape[0])
    b[0] = 1.0 / k.Lam
    x = np.linalg.solve(A, (expm(A * t) - np.eye(A.shape[0])) @ (b * rho))
    return x


# [start: solve]
def solve():
    k, th, fb = kin(), thermal(), feedback()
    P0 = 10.0e6
    A = model.linear_matrix(k, th, fb, P0)
    opts = solver_opts()
    opts["max_step"] = 0.5
    rows = []
    for rd in (0.01, 0.10, 0.50):
        rho = rd * k.beta
        r = model.simulate(k, th, fb, P0, 100.0, rho_ext=model.step(rho), **opts)
        for t in (1.0, 10.0, 100.0):
            dn_lin = linear_step(A, k, rho, t)[0]
            dn_non = r.at("P", t) / P0 - 1.0
            rows.append((rd, t, dn_non, dn_lin, dn_lin / dn_non - 1.0))
    return rows
# [end: solve]


def main():
    rows = solve()
    rep = Report()
    rep.line("Relative power change dn = P/P0 - 1 after a step at 10 MW")
    rep.table(["step $", "t s", "nonlinear", "linear", "lin/non - 1"],
              [list(r) for r in rows], [".2f", ".0f", ".5f", ".5f", "+.4f"])
    rep.save("companion/ch13/expected/l_linear.txt")


if __name__ == "__main__":
    main()
