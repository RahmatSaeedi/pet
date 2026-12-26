"""WE 13-2 (N): step response of the HRR at 10 MW with feedback.

Steps of 0.05, 0.10 and 0.20 $ (A-243) from steady state at 10 MW with the
one-node model (fuel and water one lump at the mean coolant temperature,
isothermal coefficient) and the two-node model (fuel node + coolant node).
Hand results checked: prompt jump beta/(beta - rho), the final power
P0 - rho/alpha_P, and the slow approach time (beta + a)/(lambda a) with
a = |alpha_P| P0 (one delayed group, prompt jump, fast thermal lag).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from common import data, dollar, feedback, kin, model, solver_opts, thermal
from homayoun.report import Report, write_csv


def power_coefficient(th, fb):
    """d rho / d P (1/W) of the linear steady state."""
    return model.power_defect(1.0e6, th, fb) / 1.0e6


def approach_time(r, P_final, t_from=1.0):
    """Time for the gap P_final - P to fall by a factor e after t_from: the
    first solver point past the crossing brackets it, and the crossing is
    then found on the integrator's dense output (no step-size dependence)."""
    g0 = P_final - r.at("P", t_from)
    gap = (P_final - r.P) / g0
    m = r.t >= t_from
    i = int(np.argmax(gap[m] <= np.exp(-1.0)))
    t_hi = float(r.t[m][i])
    t_lo = float(r.t[m][max(i - 1, 0)])
    f = lambda t: (P_final - r.at("P", t)) / g0 - np.exp(-1.0)  # noqa: E731
    if t_hi > t_lo and f(t_lo) > 0 >= f(t_hi):
        t_hi = brentq(f, t_lo, t_hi, xtol=1e-9)
    return t_hi - t_from


# [start: solve]
def solve():
    k, fb = kin(), feedback()
    case = data.reg("ch13.step_cases")
    P0, t_end = float(case["P0_W"]), float(case["t_end_s"])
    lam1 = k.beta / sum(b / l for b, l in zip(k.beta_i, k.lam))
    opts = solver_opts()
    opts["max_step"] = 1.0              # the step is at t = 0: no later jump
    out = []
    for nodes in (1, 2):
        th = thermal(nodes=nodes)
        aP = power_coefficient(th, fb)              # 1/W (negative)
        a = abs(aP) * P0                            # per unit relative power
        for rd in case["steps_dollar"]:
            rho = rd * k.beta
            r = model.simulate(k, th, fb, P0, t_end, rho_ext=model.step(rho),
                               **opts)
            P_final = P0 - rho / aP
            out.append(dict(nodes=nodes, rd=rd, aP=aP, res=r,
                            jump=P0 * k.beta / (k.beta - rho),
                            P_final=P_final, tau=approach_time(r, P_final),
                            tau_hand=(k.beta + a) / (lam1 * a),
                            P1=r.at("P", 1.0), P10=r.at("P", 10.0),
                            P100=r.at("P", 100.0), Pend=r.P[-1],
                            Tf=r.Tf[-1], Tc=r.Tc[-1]))
    return k, P0, t_end, out
# [end: solve]


def main():
    k, P0, t_end, out = solve()
    D = dollar()
    rep = Report()
    rep.line("Step from 10 MW with feedback (MW); hand: jump and final power")
    rep.table(["nodes", "step $", "jump", "P(1 s)", "P(10 s)", "P(100 s)",
               "P(end)", "hand end"],
              [[o["nodes"], o["rd"], o["jump"] / 1e6, o["P1"] / 1e6,
                o["P10"] / 1e6, o["P100"] / 1e6, o["Pend"] / 1e6,
                o["P_final"] / 1e6] for o in out],
              ["d", ".2f", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f"])
    rep.line()
    rep.table(["nodes", "step $", "alpha_P pcm/MW", "tau s", "hand tau s",
               "T_f end C", "T_c end C"],
              [[o["nodes"], o["rd"], o["aP"] * 1e11, o["tau"], o["tau_hand"],
                o["Tf"], o["Tc"]] for o in out],
              ["d", ".2f", ".3f", ".1f", ".1f", ".2f", ".2f"])
    rep.line("tau: time for the gap to the final power to fall by e after 1 s")
    rep.kv("end of simulation", t_end, ".0f", "s")
    rep.kv("one dollar", D * 1e5, ".1f", "pcm")
    rep.save("companion/ch13/expected/we2_step.txt")
    # figure: 0.10 $ step, both models, log-spaced times
    tt = np.logspace(-3, np.log10(t_end), 300)
    sel = {o["nodes"]: o["res"] for o in out if abs(o["rd"] - 0.10) < 1e-9}
    rows = [[t, sel[1].at("P", t) / 1e6, sel[2].at("P", t) / 1e6,
             sel[2].at("Tf", t), sel[2].at("Tc", t)] for t in tt]
    write_csv("diagrams/data/ch13-step.csv", ["t", "p1", "p2", "tf", "tc"], rows)


if __name__ == "__main__":
    main()
