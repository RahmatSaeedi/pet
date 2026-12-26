"""Lesson c: power iteration on the two-group finite-volume equations.
Prints the k history of the bare cylinder (R = 22.72 cm, H_ext = 76 cm)
and of the reflected equivalent cylinder with the trap, the number of
iterations and an estimate of the dominance ratio.
"""
from __future__ import annotations

from common import bz2, data, fuel, hrr_solve, model, trap_radius_one_position
from homayoun.report import Report


# [start: solve]
def solve():
    f = fuel("bu0")
    r_core = data.reg("hrr.fuel_trap_radius_cm")
    bare = model.fd_solve([(f, r_core)], "cyl", 0.1, bz2(), "zero",
                          data.reg("ch10.tol_k"))
    refl, _ = hrr_solve(trap_radius_one_position())
    out = []
    for name, sol in (("bare", bare), ("reflected+trap", refl)):
        out.append((name, sol.k_history, sol.iterations,
                    model.dominance_ratio(sol.k_history)))
    return out
# [end: solve]


def main():
    out = solve()
    r = Report()
    r.line("Power iteration, flat start (phi = 1, k = 1)")
    for name, hist, n, dr in out:
        r.line()
        r.line(f"{name}: {n} iterations to |dk| < 1e-9; "
               f"dominance ratio about {dr:.3f}")
        r.table(["iteration", "k"],
                [[i, hist[i]] for i in (1, 2, 3, 5, 10, 15, 20) if i < len(hist)]
                + [[len(hist) - 1, hist[-1]]],
                ["d", ".9f"])
    r.save("companion/ch10/expected/power_iter.txt")


if __name__ == "__main__":
    main()
