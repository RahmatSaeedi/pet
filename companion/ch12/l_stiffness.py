"""Lesson 12-d: the point-kinetics equations are stiff.

Eigenvalues of the 7x7 point-kinetics matrix for the HRR at +0.5 $ and
-0.5 $, the stiffness ratio, the largest stable explicit-Euler step, and
what happens to explicit Euler, backward Euler and Crank-Nicolson at steps of
1, 10 and 25 ms after a +0.5 $ step (power at 1 s vs the exact
solution).
"""
from __future__ import annotations

from common import beta_eff, hrr, model
from homayoun.report import Report


# [start: solve]
def solve():
    k = hrr()
    out = {}
    for d in (0.5, -0.5):
        ev = model.eigen_info(d * beta_eff(), k)
        out[d] = (ev, abs(ev[-1]) / min(abs(ev)), model.explicit_limit(d * beta_eff(), k))
    rho = 0.5 * beta_eff()
    exact = float(model.step_exact(rho, k, [1.0])[0])
    runs = []
    for h in (1.0e-3, 1.0e-2, 2.5e-2):
        for th, name in ((0.0, "explicit Euler"), (1.0, "backward Euler"),
                         (0.5, "Crank-Nicolson")):
            s = model.theta_solve(model.step(rho), k, 1.0, h, th)
            runs.append((name, h * 1e3, s.n[-1], s.n[-1] / exact - 1.0))
    return k, out, exact, runs
# [end: solve]


def main():
    k, out, exact, runs = solve()
    r = Report()
    for d, (ev, ratio, hmax) in out.items():
        r.line(f"HRR point-kinetics matrix, rho = {d:+.1f} $: eigenvalues (1/s)")
        r.line("  " + "  ".join(format(x, ".4g") for x in ev))
        r.kv("  stiffness ratio max|w|/min|w|", ratio, ".3g")
        r.kv("  explicit Euler stable if h <", hmax * 1e3, ".3f", "ms")
    r.line()
    r.kv("exact n(1 s) after +0.5 $", exact, ".6f")
    r.table(["method", "h ms", "n(1 s)", "rel. error"], runs,
            ["s", ".0f", ".4g", ".2e"])
    w7 = out[0.5][0][-1]
    r.line()
    r.line("Factor of the fastest term in one step, +0.5 $ (stable is not accurate)")
    r.kv("explicit Euler, h = 23 ms: 1 + h w", 1.0 + 0.023 * w7, ".3f")
    r.kv("the same after 20 steps", (1.0 + 0.023 * w7) ** 20, ".2f")
    r.kv("Crank-Nicolson, h = 0.1 s: (1 + hw/2)/(1 - hw/2)",
         (1.0 + 0.05 * w7) / (1.0 - 0.05 * w7), ".3f")
    r.kv("implicit Euler, h = 0.1 s: 1/(1 - hw)", 1.0 / (1.0 - 0.1 * w7), ".3f")
    r.save("companion/ch12/expected/l_stiffness.txt")


if __name__ == "__main__":
    main()
