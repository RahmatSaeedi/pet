"""Lesson 13-d: the three asymptotes of the zero-power transfer function.

G0(s) = 1/(s [Lambda + sum beta_i/(s + lambda_i)]). Low frequency: an
integrator 1/(s sum beta_i/lambda_i); middle: the plateau 1/beta; high: the
prompt integrator 1/(s Lambda), with the break at beta/Lambda. Also the
one-group approximation with the mean-life-weighted decay constant.
"""
from __future__ import annotations

import math

import numpy as np

from common import kin, model
from homayoun.report import Report


# [start: solve]
def solve():
    k = kin()
    b = k.beta
    S = sum(bi / li for bi, li in zip(k.beta_i, k.lam))   # s
    lam1 = b / S                         # one-group decay constant, 1/s
    w_high = b / k.Lam
    rows = []
    for w in (1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0, 1e3, 1e4):
        s = 1j * w
        g = model.G0(s, k)
        g1 = model.G0_one_group(s, b, lam1, k.Lam)
        asym = 1 / abs(s * S) if w < lam1 else (1 / b if w < w_high
                                                 else 1 / abs(s * k.Lam))
        rows.append((w, abs(g) * b, abs(g1) * b, asym * b,
                     math.degrees(np.angle(g))))
    return k, S, lam1, w_high, rows
# [end: solve]


def main():
    k, S, lam1, w_high, rows = solve()
    rep = Report()
    rep.line("Zero-power transfer function of the LEU core, |G0| in units of 1/$")
    rep.kv("beta (sum of six families)", k.beta, ".6f")
    rep.kv("Lambda", k.Lam * 1e6, ".2f", "us")
    rep.kv("sum beta_i/lambda_i", S, ".5f", "s")
    rep.kv("mean delay sum(beta_i/lam_i)/beta", S / k.beta, ".3f", "s")
    rep.kv("one-group lambda = beta/sum", lam1, ".5f", "1/s")
    rep.kv("high break beta/Lambda", w_high, ".2f", "rad/s")
    rep.kv("  as a frequency", w_high / (2 * math.pi), ".3f", "Hz")
    rep.line()
    rep.table(["omega rad/s", "|G0| 6-gr", "|G0| 1-gr", "asymptote",
               "phase deg"],
              [[w, a, b, c, p] for w, a, b, c, p in rows],
              [".0e", ".4g", ".4g", ".4g", ".2f"])
    rep.save("companion/ch13/expected/zpt_limits.txt")


if __name__ == "__main__":
    main()
