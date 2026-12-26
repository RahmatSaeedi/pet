"""Lesson 13-g-margins: the hand two-lag model of a fast positive and a slow
negative feedback (illustrative values stated in the text).

Prompt jump with one delayed group, G0 = (s + lam)/(beta s), and feedback
H = a1/(1 + s t1) + a2/(1 + s t2), reactivities a1, a2 per unit relative
power in dollars (beta = 1). Characteristic cubic c3 s^3 + c2 s^2 + c1 s +
c0 = 0; on the stability boundary s = +-i w0 with w0^2 = c1/c3 = c0/c2,
i.e. c2 c1 = c3 c0. The loop gain g scales a1 = 0.3 g and a2 = -0.5 g.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from common import data, kin
from homayoun.report import Report

_K = kin()
LAM = _K.beta / sum(b / l for b, l in zip(_K.beta_i, _K.lam))   # 1/s
_P = data.reg("ch13.two_lag_hand")                               # A-253
T1, T2 = float(_P["t1_s"]), float(_P["t2_s"])                    # lags, s
A1, A2 = float(_P["a1_dollar"]), float(_P["a2_dollar"])          # $ at g = 1


def coeffs(g):
    a1, a2 = A1 * g, A2 * g
    c3 = T1 * T2
    c2 = (T1 + T2) - (a1 * T2 + a2 * T1)
    c1 = 1.0 - (a1 + a2) - LAM * (a1 * T2 + a2 * T1)
    c0 = -LAM * (a1 + a2)
    return c3, c2, c1, c0


# [start: solve]
def solve():
    rows = []
    for g in _P["gains"]:
        c = coeffs(g)
        r = np.roots(c)
        rows.append((g, *c, c[1] * c[2] - c[0] * c[3], float(np.max(r.real))))
    gb = brentq(lambda g: (lambda c3, c2, c1, c0: c2 * c1 - c3 * c0)(*coeffs(g)),
                3.0, 3.5)
    c3, c2, c1, c0 = coeffs(gb)
    return rows, gb, math.sqrt(c1 / c3)
# [end: solve]


def main():
    rows, gb, w0 = solve()
    rep = Report()
    rep.line("Hand two-lag model: a1 = 0.3 g, a2 = -0.5 g ($), t1 0.1 s, t2 10 s")
    rep.table(["g", "c3", "c2", "c1", "c0", "c2 c1 - c3 c0", "max Re s"],
              [list(r) for r in rows],
              [".2f", ".2f", ".4f", ".4f", ".5f", "+.4f", "+.4f"])
    rep.kv("boundary loop gain g", gb, ".4f")
    rep.kv("  fast positive gain a1 there", A1 * gb, ".4f", "$")
    rep.kv("  slow negative gain a2 there", A2 * gb, ".4f", "$")
    rep.kv("  w0 = sqrt(c1/c3)", w0, ".4f", "rad/s")
    rep.kv("  f0 = w0/(2 pi)", w0 / (2 * math.pi), ".4f", "Hz")
    rep.save("companion/ch13/expected/hb_lags.txt")


if __name__ == "__main__":
    main()
