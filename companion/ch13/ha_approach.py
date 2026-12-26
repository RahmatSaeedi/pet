"""Lesson 13-e-limits (helper program): the slow approach after a step and
the tracking lag of a slow ramp, by hand and by the full model.

Hand model: one delayed group (lambda_bar), prompt jump, instantaneous
thermal response, rho_fb = -a (n - 1) with a = |alpha_P| P0. Near the final
state n_f = 1 + rho_ext/a the gap decays with
    tau(n_f) = (beta + a n_f) / (lambda_bar a n_f),
which is (beta + a)/(lambda_bar a) for a small step. For a slow ramp r
(1/s) the net reactivity settles at a constant value rho, so
(beta - rho) dn/dt - n drho/dt = lambda_bar rho n gives
beta r/a = lambda_bar rho n: the power follows the quasi-static line
1 + r t/a, late by beta/(lambda_bar a n). This is the step time constant
less 1/lambda_bar (the closed-loop transfer function gives the same:
-G'(0)/G(0)). The first version of this program used the step time
constant for the ramp as well. Ramp rate 0.1 pcm/s: teaching value.
"""
from __future__ import annotations

import numpy as np

from common import data, feedback, kin, model, solver_opts, thermal
from homayoun.report import Report
from we2_step import solve as step_solve

_R = data.reg("ch13.ramp_quasistatic")                # A-252
RAMP_PER_S = float(_R["rate_per_s"])          # 0.1 pcm/s, teaching value
T_END = float(_R["t_end_s"])


# [start: solve]
def solve():
    k, fb = kin(), feedback()
    lam1 = k.beta / sum(b / l for b, l in zip(k.beta_i, k.lam))
    _, P0, _, out = step_solve()
    rows = []
    for o in out:
        a = abs(o["aP"]) * P0
        nf = o["P_final"] / P0
        rows.append((o["nodes"], o["rd"], nf, (k.beta + a) / (lam1 * a),
                     (k.beta + a * nf) / (lam1 * a * nf), o["tau"]))
    th = thermal()
    aP = model.power_defect(1.0e6, th, fb) / 1.0e6          # 1/W
    a = abs(aP) * P0
    tau = k.beta / (lam1 * a)
    opts = solver_opts()
    opts["max_step"] = 1.0
    r = model.simulate(k, th, fb, P0, T_END, rho_ext=model.ramp(RAMP_PER_S),
                       **opts)
    ramp = []
    for t in (200.0, 400.0, 600.0):
        qs = 1.0 + RAMP_PER_S * t / a
        lag = 1.0 + RAMP_PER_S * (t - tau) / a
        tau_n = k.beta / (lam1 * a * qs)
        lag_n = 1.0 + RAMP_PER_S * (t - tau_n) / a
        ramp.append((t, r.at("P", t) / 1e6, qs * P0 / 1e6, lag * P0 / 1e6,
                     lag_n * P0 / 1e6))
    return lam1, rows, a, tau, ramp
# [end: solve]


def main():
    lam1, rows, a, tau, ramp = solve()
    rep = Report()
    rep.line("(A) slow approach after a step: hand tau vs the full model (s)")
    rep.table(["nodes", "step $", "n_f", "tau small", "tau(n_f)", "model"],
              [list(x) for x in rows],
              ["d", ".2f", ".4f", ".1f", ".1f", ".1f"])
    rep.line()
    rep.line("(B) ramp 0.1 pcm/s from 10 MW, two-node model (MW)")
    rep.kv("a = |alpha_P| P0", a * 1e5, ".2f", "pcm")
    rep.kv("lambda_bar", lam1, ".5f", "1/s")
    rep.kv("lag = beta/(lambda_bar a)", tau, ".1f", "s")
    rep.table(["t s", "model", "quasi-static", "lag", "lag at n"],
              [list(x) for x in ramp], [".0f", ".3f", ".3f", ".3f", ".3f"])
    rep.save("companion/ch13/expected/ha_approach.txt")


if __name__ == "__main__":
    main()
