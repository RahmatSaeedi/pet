"""Lesson i-wielandt: the Wielandt shift on the two-cell problem of lesson
i-power. For each shift k_s the shifted system (A - F/k_s) phi = s is solved
in every iteration; the eigenvalue estimate is k = 1/(1/gamma + 1/k_s) with
gamma = sum(F phi)/sum(s). Prints the predicted ratio
(1/k1 - 1/k_s)/(1/k2 - 1/k_s), the observed one and the iteration count."""
from __future__ import annotations

import common  # noqa: F401  (sets the import path)
from homayoun.report import Report
import lesson_i_twocell
import lib_i

SHIFTS = [None, 0.20, 0.05, 0.02]
TOL = 1e-6
BELOW = [0.95, 0.60]          # shifts below k1 (what goes wrong)


# [start: shifted]
def shifted(a, f, ks, tol=TOL, max_it=500):
    """Power iteration with a Wielandt shift ks (None = no shift)."""
    mu = 0.0 if ks is None else 1.0 / ks
    b = [[a[0][0] - mu * f[0], a[0][1]], [a[1][0], a[1][1] - mu * f[1]]]
    s, hist = [0.5, 0.5], []
    for it in range(1, max_it + 1):
        phi = lib_i.solve2(b, s)
        new = [f[0] * phi[0], f[1] * phi[1]]
        gamma = sum(new) / sum(s)
        k = 1.0 / (1.0 / gamma + mu)
        new = [x / sum(new) for x in new]
        err = max(abs(new[0] - s[0]), abs(new[1] - s[1]))
        hist.append((k, new[0], err))
        s = new
        if err < tol:
            break
    return hist
# [end: shifted]


def main():
    _, _, _, _, a, f = lesson_i_twocell.build()
    k1, k2 = lib_i.eig2_k(a, f)
    r = Report()
    r.kv("k1, k2 of the 2-cell problem", f"{k1:.6f}, {k2:.6f}")
    r.line()
    rows = []
    for dk in SHIFTS:
        ks = None if dk is None else k1 + dk
        h = shifted(a, f, ks)
        obs = h[-1][2] / h[-2][2] if len(h) > 1 else float("nan")
        rows.append(["none" if ks is None else f"k1+{dk:g}",
                     lib_i.wielandt_ratio(k1, k2, ks), obs, len(h), h[-1][0]])
    r.table(["shift k_s", "ratio pred", "ratio obs", "iterations", "k"],
            rows, ["s", ".5f", ".5f", "d", ".6f"])
    r.line("iterations until the source changes by less than 1e-6")
    r.line()
    r.line("Shifts BELOW k1: gamma_j = 1/(1/k_j - 1/k_s) and where it goes")
    rows = []
    for ks in BELOW:
        g1 = 1.0 / (1.0 / k1 - 1.0 / ks)
        g2 = 1.0 / (1.0 / k2 - 1.0 / ks)
        h = shifted(a, f, ks)
        rows.append([ks, g1, g2, len(h), h[-1][0], h[-1][1]])
    r.table(["k_s", "gamma_1", "gamma_2", "iterations", "k found", "s1"],
            rows, [".2f", ".3f", ".3f", "d", ".6f", "+.4f"])
    r.line()
    r.line("First iterations with k_s = k1 + 0.02")
    h = shifted(a, f, k1 + 0.02)
    r.table(["it", "k", "s1", "source change"],
            [[i + 1, k, s1, e] for i, (k, s1, e) in enumerate(h)],
            ["d", ".6f", ".6f", ".2e"])
    r.save("companion/ch07/expected/lesson_i_wielandt.txt")


if __name__ == "__main__":
    main()
