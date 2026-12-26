"""WE 5-11 (N): MCDA with uncertain judged scores AND uncertain weights.

Judged scores get a uniform error of +/- judged_score_halfwidth (clipped to
0-10); weights are Dirichlet around the baseline; computed scores
(reliability, cost) are kept. Probability that each option ranks first,
and the probability that B beats C, from 20 000 joint samples.
"""
from __future__ import annotations

import numpy as np

from common import data
from homayoun.report import Report
import we3_mcda

N = 20000


# [start: solve]
def solve(seed: int = 1):
    s, w0, *_ = we3_mcda.solve()
    hw = data.reg("mcda_uncertainty.judged_score_halfwidth")
    c = data.reg("mcda_uncertainty.dirichlet_concentration")
    rng = np.random.default_rng(seed)
    w = rng.dirichlet(np.asarray(w0) * c, N)                    # N x 7
    noise = rng.uniform(-hw, hw, (N,) + s.shape)
    noise[:, :, :2] = 0.0                     # computed criteria
    ss = np.clip(s[None, :, :] + noise, 0.0, 10.0)            # N x 3 x 7
    tot = np.einsum("noc,nc->no", ss, w)                        # N x 3
    first = np.bincount(tot.argmax(axis=1), minlength=3) / N
    b_over_c = float(np.mean(tot[:, 1] > tot[:, 2]))
    return hw, c, first, b_over_c, np.percentile(tot, [10, 50, 90], axis=0)
# [end: solve]


def main():
    hw, c, first, b_over_c, pct = solve(1)
    _, _, first2, b2, _ = solve(2)
    r = Report()
    r.line(f"Judged scores +/- {hw:.1f}; Dirichlet concentration {c:.0f}; {N} samples")
    r.line()
    r.table(["option", "P(rank 1)", "seed 2", "P10", "P50", "P90"],
            [[n, first[k], first2[k], *pct[:, k]] for k, n in enumerate("ABC")],
            ["s", ".3f", ".3f", ".2f", ".2f", ".2f"])
    r.kv("P(B scores above C)", b_over_c, ".3f")
    r.kv("same, seed 2", b2, ".3f")
    r.save("companion/ch05/expected/we11_mcda_mc.txt")


if __name__ == "__main__":
    main()
