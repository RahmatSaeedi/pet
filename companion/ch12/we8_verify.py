"""WE 12-8 (N): verifying the six-group solver.

Reference problem (A-220): +0.5 $ step in the HRR, power at 10 s. Four
independent routes: inhour roots and residues, the matrix exponential,
scipy Radau and scipy BDF. Then the own fixed-step theta methods: error
against the exact value for h = 0.1 ... 0.0003 s and the observed order
p = log(e1/e2)/log(h1/h2). A ramp case (0.1 $/s, 5 s) checks the time-
dependent path: Radau against Crank-Nicolson with a fine step.
"""
from __future__ import annotations

import math

import numpy as np

from common import beta_eff, data, hrr, model
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    k = hrr()
    d, tf = data.reg("ch12.verify_case")
    rho = d * beta_eff()
    rtol, atol = data.reg("ch12.solver_tol")
    ref = float(model.step_exact(rho, k, [tf])[0])
    routes = [("inhour residues", ref),
              ("matrix exponential", float(model.step_expm(rho, k, [tf])[0]))]
    for m in ("Radau", "BDF"):
        s = model.solve(model.step(rho), k, tf, t_eval=[tf], rtol=rtol,
                        atol=atol,
                        method=m)
        routes.append((f"scipy {m}", float(s.n[-1])))
    conv = []
    for h in data.reg("ch12.fixed_steps_s"):
        e = [abs(model.theta_solve(model.step(rho), k, tf, h, th).n[-1]
                 / ref - 1)
             for th in (1.0, 0.5)]
        conv.append((h, *e))
    ins = model.ramp(0.1 * beta_eff())
    a = model.solve(ins, k, 5.0, t_eval=[5.0], rtol=rtol, atol=atol).n[-1]
    b = model.theta_solve(ins, k, 5.0, 1e-4, 0.5).n[-1]
    return ref, routes, conv, (a, b)
# [end: solve]


def order(conv, col):
    return [math.log(conv[i][col] / conv[i + 1][col]) /
            math.log(conv[i][0] / conv[i + 1][0]) for i in range(len(conv) - 1)]


def main():
    ref, routes, conv, (a, b) = solve()
    r = Report()
    r.line("+0.5 $ step, HRR families: n(10 s) by four routes")
    r.table(["route", "n(10 s)", "rel. diff"],
            [[n, v, v / ref - 1.0] for n, v in routes], ["s", ".10f", ".2e"])
    r.line()
    r.line("Own theta methods: relative error of n(10 s) and observed order")
    pb, pc = order(conv, 1), order(conv, 2)
    r.table(["h s", "backward Euler", "order", "Crank-Nicolson", "order"],
            [[c[0], c[1], pb[i - 1] if i else "-", c[2], pc[i - 1] if i else "-"]
             for i, c in enumerate(conv)], [".4g", ".3e", ".3f", ".3e", ".3f"])
    r.line()
    r.line("Ramp 0.1 $/s, n(5 s): Radau against Crank-Nicolson, h = 0.1 ms")
    r.kv("Radau", a, ".10f")
    r.kv("Crank-Nicolson", b, ".10f")
    r.kv("relative difference", b / a - 1.0, ".2e")
    r.save("companion/ch12/expected/we8_verify.txt")
    write_csv("diagrams/data/ch12-verify.csv", ["h", "be", "cn"],
              [list(c) for c in conv])


if __name__ == "__main__":
    main()
