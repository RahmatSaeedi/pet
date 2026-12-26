"""Lesson 13-e: transfer function with feedback at power.

G(s) = G0/(1 - G0 H) with H(s) the feedback transfer function of the
two-node model. The open-loop gain L = -G0 H sets the crossover frequency
and the phase margin; at low frequency G tends to -1/H(0), the inverse of
the power defect per unit relative power.
"""
from __future__ import annotations

import math

import numpy as np

from common import dollar, feedback, kin, model, thermal
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    k, th, fb = kin(), thermal(), feedback()
    out = []
    for P0 in (1e3, 1e5, 1e6, 1e7):
        L = lambda f: -model.G0(2j * math.pi * f, k) * \
            model.H_feedback(2j * math.pi * f, th, fb, P0)
        H0 = model.H_feedback(1e-12j, th, fb, P0).real
        fc = model.critical_value(lambda f: abs(L(f)) - 1.0, 1e-7, 1e3)
        pm = 180.0 + math.degrees(np.angle(L(fc)))
        out.append((P0, H0, fc, pm))
    f = np.logspace(-4, 3, 141)
    curves = {P0: model.bode(lambda s: model.G_closed(s, k, th, fb, P0), f)[0]
              * k.beta for P0 in (1e5, 1e7)}
    return k, out, f, curves
# [end: solve]


def main():
    k, out, f, curves = solve()
    D = dollar()
    rep = Report()
    rep.line("Closed loop G = G0/(1 - G0 H), HRR two-node model, L = -G0 H")
    rep.table(["P0 W", "H(0) $/unit n", "1/|H(0)| per $", "crossover Hz",
               "phase margin"],
              [[p, h / D, D / abs(h), fc, pm] for p, h, fc, pm in out],
              [".0e", ".5f", ".4g", ".3g", ".1f"])
    rep.line()
    rep.line("|G| beta (per dollar) at selected frequencies")
    rows = []
    for x in (1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0):
        i = int(np.argmin(abs(f - x)))
        g0 = abs(model.G0(2j * math.pi * f[i], k)) * k.beta
        rows.append([f[i], g0, curves[1e5][i], curves[1e7][i]])
    rep.table(["f Hz", "zero power", "100 kW", "10 MW"], rows,
              [".0e", ".4g", ".4g", ".4g"])
    rep.save("companion/ch13/expected/closed_loop.txt")
    write_csv("diagrams/data/ch13-closed.csv", ["f", "g5", "g7"],
              [[a, b, c] for a, b, c in zip(f, curves[1e5], curves[1e7])])


if __name__ == "__main__":
    main()
