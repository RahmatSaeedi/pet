"""Lesson 13-h-limits: how far does the Nordheim-Fuchs model carry?

A 1.50 $ excursion from 1 W, five models side by side:
  NF closed form with gamma_D (Doppler only, adiabatic fuel) and gamma_M
  (fuel and water mixed); the numerical adiabatic burst with gamma_D
  (prompt only and six families); the full two-node model (both
  coefficients, heat transfer to the flow) for a STEP of 1.50 $; and the
  same full model for the benchmark's RAMP of 1.50 $ in 0.5 s, against the
  ANL self-limited result. No shutdown in any case.
"""
from __future__ import annotations

import numpy as np

from common import data, dollar, feedback, kin, model, solver_opts, thermal
from homayoun.report import Report
from we3_nf import gammas
from we6_fast import run


def _peak(r):
    i = int(np.argmax(r.P))
    return r.P[i], r.E[i], r.t[i]


# [start: solve]
def solve():
    k, D = kin(), dollar()
    gD, gM, th, fb = gammas()
    rho0 = 1.50 * k.beta              # the step in units of the families
    s0 = (rho0 - k.beta) / k.Lam
    rows = []
    for name, g in (("NF closed, gamma_D", gD), ("NF closed, gamma_M", gM)):
        nf = model.nordheim_fuchs(s0, k.Lam, g)
        rows.append((name, nf["P_max"], nf["E_peak"], nf["fwhm"]))
    t_end = 0.6
    for name, dl in (("adiabatic, prompt only", False),
                     ("adiabatic, six families", True)):
        r = model.adiabatic_burst(k, rho0, gD, 1.0, t_end, delayed=dl)
        P, E, _ = _peak(r)
        rows.append((name, P, E, float("nan")))
    opts = solver_opts()
    opts["max_step"] = 1.0e-3
    step = model.simulate(k, th, fb, 1.0, 0.6, rho_ext=model.step(rho0),
                          **opts)
    P, E, _ = _peak(step)
    rows.append(("full model, step", P, E, float("nan")))
    ramp = run(k, th, fb, 1.50, None, 1.0)
    P, E, _ = _peak(ramp)
    rows.append(("full model, 0.5 s ramp", P, E, float("nan")))
    anl = data.reg("hrr_safety13.anl_selflimited_leu")
    rows.append(("ANL, 0.5 s ramp", anl["p_peak_MW"] * 1e6,
                 anl["e_peak_MJ"] * 1e6, float("nan")))
    return s0, rows
# [end: solve]


def main():
    s0, rows = solve()
    rep = Report()
    rep.line("1.50 $ from 1 W without shutdown: peak power and energy to peak")
    rep.kv("prompt inverse period s0", s0, ".2f", "1/s")
    rep.table(["model", "P_max MW", "E to peak MJ", "FWHM ms"],
              [[n, p / 1e6, e / 1e6, w * 1e3 if np.isfinite(w) else "-"]
               for n, p, e, w in rows], ["", ".1f", ".3f", ".2f"])
    rep.save("companion/ch13/expected/l_nf_limits.txt")


if __name__ == "__main__":
    main()
