"""Lesson sec-ch30-e-blank: the blank, the Currie limits and where the
Gaussian rule fails (small counts).

    python companion/ch30/l_e_blank.py
"""
import math

import numpy as np
from scipy.stats import poisson

from common import Report, model, save


def main() -> None:
    rep = Report()
    b, ka = 400.0, 1.645
    rep.line(f"Expected background in the peak window B = {b:.0f} counts")
    rows = []
    for name, ratio in (("blank known exactly", 0.0),
                        ("sidebands n/2m = 0.25", 0.25),
                        ("sidebands n/2m = 0.50", 0.50),
                        ("paired, same time", 1.0)):
        s0, lc, ld = model.currie(b, ratio, ka, ka)
        rows.append([name, ratio, s0, lc, ld])
    rep.table(["blank", "ratio", "sigma0", "L_C", "L_D"], rows,
              ["s", ".2f", ".2f", ".2f", ".2f"])
    rep.line()
    # Monte Carlo with a sideband estimate (ratio 0.5): m = n channels each side
    ratio = 0.5
    s0, lc, ld = model.currie(b, ratio)
    rng = np.random.default_rng(3010)
    n = 400000
    per = b / 10.0                       # counts per channel; peak n = 10
    gross0 = rng.poisson(b, n)
    side = rng.poisson(per * 20.0, n)    # 2m = 20 channels in total
    est = side * (10.0 / 20.0)           # n/2m times the sideband sum
    net0 = gross0 - est
    net_d = rng.poisson(b + ld, n) - rng.poisson(per * 20.0, n) * 0.5
    naive = ka * math.sqrt(b)            # forgetting the blank's own noise
    rep.line(f"Monte Carlo, sidebands n/2m = {ratio}, {n} trials")
    rep.kv("P(net > L_C | no signal)", float(np.mean(net0 > lc)), ".4f")
    rep.kv("P(net <= L_C | signal = L_D)", float(np.mean(net_d <= lc)), ".4f")
    rep.kv("P(net > k sqrt(B) | no signal)", float(np.mean(net0 > naive)), ".4f")
    rep.kv("nominal alpha = beta", 0.05, ".4f")
    rep.line()
    # small counts: Gaussian rule vs exact Poisson, blank known
    rep.line("Small background, blank known: Gaussian rule vs exact Poisson")
    rows = []
    for bb in (0.5, 2.5, 10.0, 50.0, 400.0):
        s0b, lcb, ldb = model.currie(bb, 0.0)
        crit = bb + lcb                      # decide 'present' if gross > crit
        c_int = math.floor(crit) + 1         # smallest integer gross above it
        alpha_g = float(poisson.sf(c_int - 1, bb))
        c_ex = int(poisson.isf(0.05, bb)) + 1   # smallest c with P(N>=c) <= 0.05
        rows.append([bb, c_int, alpha_g, c_ex])
    rep.table(["B", "c_gauss", "alpha(gauss)", "c_exact"], rows,
              [".1f", "d", ".4f", "d"])
    save(rep, "l_e_blank")


if __name__ == "__main__":
    main()
