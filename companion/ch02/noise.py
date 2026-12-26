"""Chapter 2 lessons (sec-ch02-e-poisson, sec-ch02-e-nec): counting noise.

(1) Poisson counts: the sample variance equals the mean, so the relative
noise is 1/sqrt(N). (2) A Monte Carlo check of the NEC derivation: prompts
P ~ Poisson(T+S+R); the randoms estimate is either the exact mean R (a
smooth estimate, k = 1) or a delayed-window count D ~ Poisson(R) (k = 2);
the scatter estimate is exact. Var(P - S - R_est) is compared with T+S+kR
and the NEC T^2/Var with T^2/(T+S+kR). Teaching values A-031 (tag c).
"""
from __future__ import annotations

import numpy as np

import model
from inputs import data
from homayoun.report import Report


# [start: solve]
def solve():
    t, s, r, n, seed = data.reg("teach02.nec_mc")
    rng = np.random.default_rng(int(seed))
    pois = []
    for mean in (100, 10000):
        x = rng.poisson(mean, int(n))
        pois.append((mean, x.mean(), x.var(ddof=1)))
    p = rng.poisson(t + s + r, int(n))           # prompts per frame
    d = rng.poisson(r, int(n))                   # delayed window per frame
    t1 = p - s - r                               # smooth randoms estimate
    t2 = p - s - d                               # delayed-window estimate
    rows = []
    for k, est in ((1, t1), (2, t2)):
        var = est.var(ddof=1)
        rows.append((k, est.mean(), var, t + s + k * r, t * t / var,
                     float(model.necr(t, s, r, k))))
    return (t, s, r, int(n)), pois, rows
# [end: solve]


def main():
    (t, s, r, n), pois, rows = solve()
    rep = Report()
    rep.line(f"Poisson counts, {n} repetitions")
    rep.table(["mean", "sample mean", "sample var", "rel noise"],
              [[m, a, v, v ** 0.5 / a] for m, a, v in pois],
              ["d", ".2f", ".1f", ".4f"])
    rep.line()
    rep.line(f"NEC check: T = {t}, S = {s}, R = {r} counts per frame")
    rep.table(["k", "mean T_est", "var MC", "T+S+kR", "NEC MC",
               "NEC formula"], [list(x) for x in rows],
              ["d", ".1f", ".1f", ".0f", ".1f", ".1f"])
    rep.line("k = 1: randoms known exactly; k = 2: delayed-window estimate")
    rep.save("companion/ch02/expected/noise.txt")


if __name__ == "__main__":
    main()
