"""Lesson 13-g-poles: poles of the HRR with feedback against power.

Hand model: prompt jump (Lambda -> 0), one delayed group (lambda = beta /
sum beta_i/lambda_i) and the one-node lump (C = Cf + Cc, K = 2 W cp, alpha =
isothermal coefficient): beta C s^2 + (beta K - alpha P0) s - alpha P0 lam = 0.
Its two roots are compared with the eigenvalues of the full one-node and
two-node models (six families, finite Lambda) at the powers of A-245.
"""
from __future__ import annotations

import cmath

import numpy as np

from common import data, feedback, kin, model, thermal
from homayoun.report import Report, write_csv


def hand_roots(beta, lam, C, K, alpha, P0):
    a, b, c = beta * C, beta * K - alpha * P0, -alpha * P0 * lam
    d = cmath.sqrt(b * b - 4 * a * c)
    r = sorted([(-b + d) / (2 * a), (-b - d) / (2 * a)], key=lambda z: -z.real)
    wn = (c / a) ** 0.5
    zeta = b / (2 * a * wn)
    return r, wn, zeta


# [start: solve]
def solve():
    k, fb = kin(), feedback()
    th1, th2 = thermal(nodes=1), thermal(nodes=2)
    lam1 = k.beta / sum(b / l for b, l in zip(k.beta_i, k.lam))
    C, K, alpha = th1.Cf + th1.Cc, 2.0 * th1.Wcp, fb.af + fb.ac
    rows = []
    for P_MW in data.reg("ch13.stability_cases")["powers_MW"]:
        P0 = P_MW * 1e6
        (r1, r2), wn, zeta = hand_roots(k.beta, lam1, C, K, alpha, P0)
        e1 = model.poles(k, th1, fb, P0)
        e1 = e1[np.abs(e1 + 1.0) > 1e-9]          # drop the dummy fuel state
        e2 = model.poles(k, th2, fb, P0)
        pair = [z for z in e2 if z.imag > 1e-9]
        rows.append(dict(P=P_MW, r1=r1, r2=r2, wn=wn, zeta=zeta,
                         s1=e1[0], s2=e2[0], cplx=int(np.sum(np.abs(e2.imag)
                                                              > 1e-9)),
                         pair=pair[0] if pair else None))
    return lam1, C, K, alpha, rows
# [end: solve]


def main():
    lam1, C, K, alpha, rows = solve()
    rep = Report()
    rep.line("Hand second-order model (prompt jump, one group, one node)")
    rep.kv("lambda (one group)", lam1, ".5f", "1/s")
    rep.kv("C = Cf + Cc", C / 1e3, ".2f", "kJ/K")
    rep.kv("K = 2 W cp", K / 1e6, ".4f", "MW/K")
    rep.kv("alpha (isothermal, af + ac)", alpha * 1e5, ".3f", "pcm/K")
    rep.line()
    rep.table(["P MW", "hand slow", "hand fast", "zeta", "1-node slow",
               "2-node slow", "complex"],
              [[r["P"], r["r1"].real, r["r2"].real, r["zeta"], r["s1"].real,
                r["s2"].real, r["cplx"]] for r in rows],
              [".3g", ".4g", ".4g", ".4g", ".4g", ".4g", "d"])
    rep.line("slow/fast: roots in 1/s; complex: number of complex eigenvalues")
    rep.line()
    rep.line("Complex pair of the two-node model (thermal-neutronic mode)")
    rep.table(["P MW", "real 1/s", "imag 1/s", "f Hz", "damping ratio"],
              [[r["P"], r["pair"].real, r["pair"].imag,
                r["pair"].imag / (2 * np.pi), -r["pair"].real / abs(r["pair"])]
               for r in rows if r["pair"] is not None],
              [".3g", ".4g", ".4g", ".3f", ".3f"])
    rep.save("companion/ch13/expected/l_poles.txt")
    write_csv("diagrams/data/ch13-poles.csv",
              ["P", "hand", "one", "two"],
              [[r["P"], -r["r1"].real, -r["s1"].real, -r["s2"].real]
               for r in rows])


if __name__ == "__main__":
    main()
