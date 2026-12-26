"""WE 16-1 (M): Monte Carlo 1/sqrt(N) convergence.

The uncollided transmission of the chapter's tally slab (Sigma_t 0.5 /cm,
4 cm, optical thickness 2; A-312) is estimated analog: each history samples
a flight distance d = -ln(xi)/Sigma_t and scores 1 if d > L. The exact value
is p = e^-2, so the true error of every estimate is known. For each N
(A-303 mc_sqrtn) the estimate is repeated with independent streams; the
observed spread of the repeats is compared with sqrt(p(1-p)/N).
"""
from __future__ import annotations

import math

import numpy as np

from common import model, reg
from homayoun.report import Report, write_csv


# [start: solve]
def estimate(rng, n, s_t, L):
    """One analog estimate of P(d > L) from n histories, with its own
    sample-based standard error."""
    d = -np.log(rng.random(n)) / s_t        # flight distances
    score = (d > L).astype(float)           # 1 if transmitted
    m = score.mean()
    s = score.std(ddof=1) / math.sqrt(n)    # estimated sd of the mean
    return m, s


def study():
    s_t, L = reg("ch16.tally_slab")[:2]
    ns, repeats, seed = reg("ch16.mc_sqrtn")
    p = math.exp(-s_t * L)
    root = np.random.SeedSequence(seed)
    rows = []
    for n, ss in zip(ns, root.spawn(len(ns))):
        est = [estimate(np.random.default_rng(s), n, s_t, L)
               for s in ss.spawn(repeats)]
        m = np.array([e[0] for e in est])
        s = np.array([e[1] for e in est])
        sd_true = math.sqrt(p * (1 - p) / n)
        in1 = np.mean(np.abs(m - p) <= s)          # 1-sigma coverage
        in2 = np.mean(np.abs(m - p) <= 2 * s)
        rows.append([n, m.mean(), m.std(ddof=1), sd_true, s.mean(), in1, in2])
    return p, rows
# [end: solve]


def main():
    p, rows = study()
    ns, repeats, seed = reg("ch16.mc_sqrtn")
    r = Report()
    r.line("WE 16-1: analog transmission through optical thickness 2")
    r.kv("exact p = exp(-2)", p, ".6f")
    r.kv("relative sd per history sqrt((1-p)/p)", math.sqrt((1 - p) / p), ".4f")
    r.kv("repeats per N", repeats, "d")
    r.table(["N", "mean of reps", "sd of reps", "sqrt(p(1-p)/N)", "mean s_hat"],
            [row[:5] for row in rows], ["d", ".6f", ".3e", ".3e", ".3e"])
    r.line()
    r.table(["N", "R = sd/p", "R sqrt(N)", "FOM 1/(R^2 N)", "in 1s", "in 2s"],
            [[row[0], row[2] / p, row[2] / p * math.sqrt(row[0]),
              1 / ((row[2] / p) ** 2 * row[0]), row[5], row[6]] for row in rows],
            ["d", ".3e", ".3f", ".4f", ".2f", ".2f"])
    r.kv("FOM expected p/(1-p)", p / (1 - p), ".4f")
    r.save("companion/ch16/expected/we1_sqrtn.txt")
    write_csv("diagrams/data/ch16-sqrtn.csv", ["N", "sd_reps", "sd_theory"],
              [[row[0], row[2], row[3]] for row in rows])


if __name__ == "__main__":
    main()
