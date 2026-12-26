"""Lesson 12-d (solver): the book's solver against published solutions.

B. D. Ganapol (Nucl. Sci. Eng. 198 (2024) 1497, arXiv:2406.11822) solved the
point-kinetics equations with converged, accelerated Taylor series and prints
twelve digits. Nothing is shared with model.solve except the equations: other
author, other method (Taylor series against an implicit Runge-Kutta step with
error control), other parameter sets. The check tests the SOLUTION of the
equations; it says nothing about the physics left out of them.

    python companion/ch12/l_bench.py
"""
from __future__ import annotations

from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    out = []
    for key, pars, dollars, is_ramp in (
            ("ganapol_step_m05", "ganapol_tri", -0.5, False),
            ("ganapol_ramp_01", "ganapol_triii", 0.1, True)):
        p = data.reg(f"ch12.{pars}")
        k = model.make_set(pars, p["beta_i"], p["lam"], p["Lam_s"])
        rho = dollars * k.beta
        fun = model.ramp(rho) if is_ramp else model.step(rho)
        pub = data.reg(f"ch12.{key}")
        s = model.solve(fun, k, pub["t"][-1], t_eval=pub["t"], rtol=1e-12, atol=1e-14)
        out.append((key, [(t, a, b, b / a - 1.0)
                          for t, a, b in zip(pub["t"], pub["n"], s.n)]))
    return out
# [end: solve]


def main():
    r = Report()
    titles = {"ganapol_step_m05": "step of -0.5 $ (set of Table A.II, Lambda = 500 us)",
              "ganapol_ramp_01": "ramp of 0.1 $/s (set of Table A.IV, Lambda = 20 us)"}
    for key, rows in solve():
        r.line(titles[key])
        r.table(["t s", "published n", "model.solve", "rel. diff"], rows,
                [".1f", ".12g", ".12g", ".0e"])
        r.line()
    r.save("companion/ch12/expected/l_bench.txt")


if __name__ == "__main__":
    main()
