"""Chapter 17 lesson h: tolerance factors of the normal distribution,
order statistics of the sample maximum, and Wilks sample sizes.

Outputs: expected/l_tolerance.txt, l_order.txt, l_wilks.txt;
plot data diagrams/data/ch17-wilks.csv, ch17-maxcov.csv."""
from __future__ import annotations

import math

import numpy as np
from scipy import stats

import common as c
import model
from homayoun.report import Report, write_csv


def main():
    st = c.R("ch17.bepu")
    r = Report()
    r.line("one-sided normal tolerance factor k: mean + k s covers gamma")
    r.line("of the population with confidence beta (noncentral t):")
    rows = []
    for n in (10, 30, 59, 100, 300, 1000):
        rows.append([n, model.normal_tolerance_k(n, 0.95, 0.95),
                     model.normal_tolerance_k(n, 0.95, 0.50)])
    r.table(["n", "k (95/95)", "k (95/50)"], rows, ["d", ".4f", ".4f"])
    r.kv("z_0.95 (n -> infinity)", float(stats.norm.ppf(0.95)), ".4f")
    r.kv("NIST check: n 43, p 0.90, conf 0.99",
         model.normal_tolerance_k(43, 0.90, 0.99), ".4f")
    r.save("companion/ch17/expected/l_tolerance.txt")

    rng = np.random.default_rng(st["seed"])
    r = Report()
    r.line("probability that all N samples lie below the 95 % quantile:")
    rows = [[N, 0.95 ** N, 1 - 0.95 ** N] for N in (1, 2, 10, 30, 45, 58, 59, 100)]
    r.table(["N", "0.95^N", "1 - 0.95^N"], rows, ["d", ".4f", ".4f"])
    r.line()
    N = st["n_runs"][0]
    reps = st["n_repeat"]
    U = rng.random((reps, N))
    cov_max = U.max(axis=1)
    r.line(f"simulation: {reps} sets of N = {N} uniform samples;")
    r.line("coverage of the set maximum = F(x_max):")
    r.kv("fraction of sets with coverage >= 0.95", float(np.mean(cov_max >= 0.95)), ".4f")
    r.kv("theory 1 - 0.95^59", 1 - 0.95 ** N, ".4f")
    r.kv("mean coverage, theory N/(N+1)",
         f"{cov_max.mean():.4f}  {N / (N + 1):.4f}")
    r.kv("5 % and 50 % points of the coverage",
         f"{np.percentile(cov_max, 5):.4f}  {np.percentile(cov_max, 50):.4f}")
    r.kv("theory: 0.05^(1/N), 0.5^(1/N)",
         f"{0.05 ** (1 / N):.4f}  {0.5 ** (1 / N):.4f}")
    r.save("companion/ch17/expected/l_order.txt")
    edges = np.linspace(0.90, 1.0, 41)
    h, _ = np.histogram(cov_max, edges)
    mids = (edges[:-1] + edges[1:]) / 2
    write_csv("diagrams/data/ch17-maxcov.csv", ["x", "dens", "theory"],
              [[m, hh / (reps * (edges[1] - edges[0])), N * m ** (N - 1)]
               for m, hh in zip(mids, h)])
    # `ybar interval` wants the left edge of every bar and a closing edge
    write_csv("diagrams/data/ch17-maxcov-bars.csv", ["x", "dens"],
              [[e, hh / (reps * (edges[1] - edges[0]))]
               for e, hh in zip(edges, np.append(h, 0))])

    r = Report()
    r.line("Wilks sample sizes N (smallest N with confidence >= beta):")
    rows = []
    for g, b in ((0.95, 0.95), (0.90, 0.90), (0.95, 0.99), (0.99, 0.95)):
        rows.append([f"{100 * g:.0f}/{100 * b:.0f}"]
                    + [model.wilks_n(g, b, m) for m in (1, 2, 3, 4)]
                    + [model.wilks_n(g, b, m, True) for m in (1, 2)])
    r.table(["gamma/beta", "1-s m=1", "m=2", "m=3", "m=4", "2-s m=1", "m=2"],
            rows, ["s", "d", "d", "d", "d", "d", "d"])
    r.kv("closed form ln(0.05)/ln(0.95)", model.wilks_first_order_closed(0.95, 0.95), ".3f")
    r.line("confidence actually reached at the Wilks sizes (95/95):")
    r.kv("one-sided, m = 1, N = 59", model.coverage_conf(59, 0.95, 1), ".4f")
    r.kv("one-sided, m = 1, N = 58", model.coverage_conf(58, 0.95, 1), ".4f")
    r.kv("one-sided, m = 2, N = 93", model.coverage_conf(93, 0.95, 2), ".4f")
    r.kv("two-sided, m = 1, N = 93", model.coverage_conf_two_sided(93, 0.95, 1), ".4f")
    r.kv("one-sided, m = 3, N = 124", model.coverage_conf(124, 0.95, 3), ".4f")
    r.save("companion/ch17/expected/l_wilks.txt")
    write_csv("diagrams/data/ch17-wilks.csv", ["N", "m1", "m2", "m3"],
              [[N, model.coverage_conf(N, 0.95, 1), model.coverage_conf(N, 0.95, 2),
                model.coverage_conf(N, 0.95, 3)] for N in range(1, 201)])


if __name__ == "__main__":
    main()
