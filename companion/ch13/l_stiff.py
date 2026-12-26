"""Lesson 13-e-numerics: why the coupled model is stiff, and what it costs.

(1) Eigenvalues of the linearised two-node model at 10 MW (time scales and
    stiffness ratio). (2) Explicit Euler on the full nonlinear model for a
    0.10 $ step: stable just below h = 2/|lambda_max|, blows up just above.
(3) Implicit (backward) Euler with Newton at steps 1000 times larger.
(4) Verification at zero power (no feedback), 0.5 $ step: the coupled
    solver of this chapter against Chapter 12's reference solver
    (ch12 model.solve, the book's point-kinetics solver) and against the
    exact inhour-residue solution (ch12 model.step_exact).
"""
from __future__ import annotations

import numpy as np

from common import feedback, kin, model, solver_opts, thermal
from homayoun.report import Report


# [start: solve]
def solve():
    k, th, fb = kin(), thermal(), feedback()
    P0, rho, t_end = 10.0e6, 0.10 * k.beta, 2.0
    ev = model.poles(k, th, fb, P0)               # eigenvalues, 1/s
    lam_max = float(np.max(np.abs(ev.real)))
    h_lim = 2.0 / lam_max                         # explicit Euler limit, s
    f = model.rhs_function(k, th, fb, P0, model.step(rho))
    y0 = model.initial_state(k, th, P0)
    ref = model.simulate(k, th, fb, P0, t_end, rho_ext=model.step(rho),
                         **solver_opts()).P[-1] / P0
    expl = [(x, model.explicit_euler(f, y0, t_end, x * h_lim)[0])
            for x in (0.5, 0.9, 1.5)]
    impl = [(h, *model.implicit_euler(f, y0, t_end, h)) for h in (0.1, 0.01)]
    # zero-power verification: tiny power, no feedback
    zero = model.Feedback(0.0, 0.0)
    r0 = 0.5 * k.beta
    sim = model.simulate(k, th, zero, 1.0, 10.0, rho_ext=model.step(r0),
                         **solver_opts())
    pk = model.reference_kinetics()               # Chapter 12 model
    ref12 = pk.solve(pk.step(r0), k, 10.0, rtol=1e-10, atol=1e-14).n[-1]
    exact = float(pk.step_exact(r0, k, [10.0])[0])
    return ev, lam_max, h_lim, ref, expl, impl, (sim.P[-1], ref12), exact
# [end: solve]


def main():
    ev, lam_max, h_lim, ref, expl, impl, (n10, n12), exact = solve()
    rep = Report()
    rep.line("Eigenvalues of the linearised two-node model at 10 MW (1/s)")
    rep.table(["#", "real part", "imag part", "time scale s"],
              [[i + 1, e.real, e.imag, 1.0 / abs(e.real)]
               for i, e in enumerate(ev)], ["d", ".5g", ".4g", ".4g"])
    rep.kv("stiffness ratio max/min |Re|", lam_max / np.min(np.abs(ev.real)),
           ".3g")
    rep.kv("explicit Euler limit 2/|lam_max|", h_lim * 1e3, ".4f", "ms")
    k = kin()
    rep.kv("  after the step, 2 Lambda/(beta-rho)",
           2 * k.Lam / (0.9 * k.beta) * 1e3, ".4f", "ms")
    rep.line()
    rep.line("0.10 $ step from 10 MW: n = P/P0 at t = 2 s")
    rep.kv("reference (Radau, adaptive)", ref, ".6f")
    for x, n in expl:
        rep.kv(f"explicit Euler h = {x:.1f} x limit",
               "blows up" if not np.isfinite(n) else f"{n:.6f}")
    for h, y, it in impl:
        rep.kv(f"implicit Euler h = {h:g} s", y[0], ".6f")
        rep.kv("  most Newton iterations per step", it, "d")
    rep.line()
    rep.line("Zero-power check: 0.5 $ step, n(10 s)")
    rep.kv("this chapter's coupled solver", n10, ".6f")
    rep.kv("Ch 12 reference solver", n12, ".6f")
    rep.kv("exact (inhour residues, Ch 12)", exact, ".6f")
    rep.kv("coupled / reference - 1", n10 / n12 - 1.0, ".2e")
    rep.kv("reference / exact - 1", n12 / exact - 1.0, ".2e")
    rep.save("companion/ch13/expected/l_stiff.txt")


if __name__ == "__main__":
    main()
