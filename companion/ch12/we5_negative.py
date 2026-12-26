"""WE 12-5 (A): power after a large negative insertion; the ~80 s period.

HRR critical at 10 MW. (1) An instantaneous -10 $ step; (2) the benchmark
negative insertion shape, -10 $ linear in 0.5 s (problem definition of
TECDOC-643, tag b). Fission power (no decay heat) at 0.5, 1, 10, 60 and
300 s, the asymptotic period from the inhour equation and the long-time
amplitude A_1. The asymptotic period for the three data sets.
"""
from __future__ import annotations

from common import beta_eff, data, model, sets, spec
from homayoun.report import Report

TIMES = [0.5, 1.0, 10.0, 60.0, 300.0]


# [start: solve]
def solve():
    k = sets()[0]
    p0 = float(data.reg("hrr.power"))                       # MW
    worth = spec("tr_scram_worth") * beta_eff()
    n_step = model.step_exact(-worth, k, TIMES)
    rod = model.scram(worth, 0.0, spec("tr_scram_time"))
    s = model.solve(rod, k, TIMES[-1], t_eval=TIMES, rtol=1e-11, atol=1e-16)
    w, A = model.step_residues(-worth, k)
    asym = []
    for kk in sets():
        w1 = model.inhour_roots(-spec("tr_scram_worth") * kk.beta, kk)[0]
        asym.append((kk.name, -1.0 / w1, 1.0 / kk.l[0]))
    jump = model.prompt_jump_ratio(-worth, k.beta)
    return p0, n_step, s.n, w, A, asym, jump
# [end: solve]


def main():
    p0, ns, nr, w, A, asym, jump = solve()
    r = Report()
    r.line("HRR at 10 MW: fission power after -10 $ (no decay heat)")
    r.table(["t s", "step: P MW", "0.5 s ramp: P MW", "ratio"],
            [[t, p0 * a, p0 * b, b / a] for t, a, b in zip(TIMES, ns, nr)],
            [".1f", ".5g", ".5g", ".4f"])
    r.kv("asymptotic period -1/omega_1", -1.0 / w[0], ".2f", "s")
    r.kv("amplitude of that mode A_1", A[0], ".5f")
    r.kv("prompt drop beta/(beta-rho)", jump, ".5f")
    r.line()
    r.table(["set", "-1/omega_1 s", "1/lambda_1 s"], asym, ["s", ".2f", ".2f"])
    r.save("companion/ch12/expected/we5_negative.txt")


if __name__ == "__main__":
    main()
