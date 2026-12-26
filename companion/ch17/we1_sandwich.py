"""WE 17-1 (A): the sandwich rule with a toy 3 x 3 covariance matrix
nine terms by hand, the eigen check, the effect of each
correlation, and a sampling check.

Output: expected/we1_sandwich.txt."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model
from homayoun.report import Report


# [start: solve]
def solve():
    t = c.R("ch17.toy_cov")
    sd, P, S = np.array(t["sd"]), np.array(t["corr"]), np.array(t["S"])
    C = model.cov_from_sd_corr(sd, P)
    terms = model.contributions(S, C)
    var = model.sandwich(S, C)
    var0 = model.sandwich(S, np.diag(np.diag(C)))
    w, Q = model.eig_sym(C)
    rng = np.random.default_rng(c.R("ch17.sampling")["seed"])
    X = model.sample_normal(np.zeros(3), C, c.R("ch17.sampling")["n_big"], rng)
    y = X @ S
    return t, C, terms, var, var0, w, Q, y
# [end: solve]


def main():
    t, C, terms, var, var0, w, Q, y = solve()
    n = t["names"]
    r = Report()
    r.line("toy covariance (relative), units 1e-4:")
    r.table([""] + n, [[n[i]] + [1e4 * C[i, j] for j in range(3)] for i in range(3)],
            ["s", "+.4f", "+.4f", "+.4f"])
    r.kv("sensitivities S", "  ".join(f"{x:+.2f}" for x in t["S"]))
    r.line("the nine terms S_i C_ij S_j (1e-4):")
    r.table([""] + n, [[n[i]] + [1e4 * terms[i, j] for j in range(3)] for i in range(3)],
            ["s", "+.4f", "+.4f", "+.4f"])
    r.kv("diagonal sum (1e-4)", 1e4 * np.trace(terms), ".4f")
    r.kv("off-diagonal sum (1e-4)", 1e4 * (terms.sum() - np.trace(terms)), "+.4f")
    r.kv("variance (1e-4)", 1e4 * var, ".4f")
    r.kv("u(R) with correlations (%)", 100 * math.sqrt(var), ".4f")
    r.kv("u(R) correlations ignored (%)", 100 * math.sqrt(var0), ".4f")
    r.line()
    r.line("eigenvalues of C (1e-4) and the projections q_k . S:")
    proj = Q.T @ np.array(t["S"])
    r.table(["k", "kappa_k", "q_k . S", "kappa (q.S)^2"],
            [[k + 1, 1e4 * w[k], proj[k], 1e4 * w[k] * proj[k] ** 2] for k in range(3)],
            ["d", ".4f", "+.4f", ".4f"])
    r.kv("sum of the last column (1e-4)", 1e4 * float(np.sum(w * proj ** 2)), ".4f")
    r.kv("all eigenvalues > 0", bool(np.all(w > 0)))
    r.line()
    r.line("one correlation at a time set to zero:")
    P = np.array(t["corr"])
    rows = []
    for (i, j) in ((0, 1), (1, 2), (0, 2)):
        Pz = P.copy()
        Pz[i, j] = Pz[j, i] = 0.0
        Cz = model.cov_from_sd_corr(t["sd"], Pz)
        rows.append([f"r({n[i]},{n[j]}) = 0", 100 * math.sqrt(model.sandwich(t["S"], Cz))])
    r.table(["case", "u(R) %"], rows, ["s", ".4f"])
    st = model.sample_stats(y)
    r.line()
    r.kv(f"sampling check, {len(y)} samples: sd (%)", 100 * st["sd"], ".4f")
    r.kv("se of that sd (%)", 100 * st["se_sd"], ".4f")
    r.save("companion/ch17/expected/we1_sandwich.txt")


if __name__ == "__main__":
    main()
