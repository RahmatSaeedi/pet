"""Lessons sec-ch26-g-pneumatic and -g-transit: a short pneumatic shot and
the decay in transit. Delivered fraction of the saturation activity
(eq-ch26-shot), the ramp-in during travel, the best shot length for a
fixed turnaround, and the rate per atom against the trap.

    python companion/ch26/l_pneumatic.py
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize_scalar

from common import Report, model, save, sigma, spectrum, t26, write_csv, BARN

NUC = {"Al-28": ("Al-27", 2.245 * 60.0), "Mn-56": ("Mn-55", 2.5789 * 3600.0)}


def rate_per_atom(nuc: str, phi_th: float, f: float, g: float = 1.0) -> float:
    s0, i0 = sigma(nuc, "sigma_g"), sigma(nuc, "I_g")
    return (s0 * g * phi_th + i0 * phi_th / f) * BARN


def main() -> None:
    p = t26("pneumatic")
    t_in, t_out, ramp = p["t_in_s"], p["t_out_s"], p["ramp_fraction"]
    rep = Report()
    rep.line(f"Transit: {t_in:.0f} s in (mean flux {ramp:.0%}), {t_out:.0f} s out")
    rep.line("Delivered activity / saturation activity of one shot")
    rows = []
    for nm, (tgt, t12) in NUC.items():
        lam = math.log(2.0) / t12
        for ti in p["t_irr_s"]:
            full = 1.0 - math.exp(-lam * ti)
            d = model.delivered_fraction(lam, t_in, ti, t_out, ramp)
            rows.append([nm, t12, ti, full, math.exp(-lam * t_out), d, d / full])
    rep.table(["nuclide", "T1/2 s", "t_irr s", "1-e^-lt", "e^-l t_out", "delivered", "d/full"],
              rows, ["", ".0f", ".0f", ".4f", ".4f", ".4f", ".4f"])
    rep.line("delivered = (1 - e^{-l t})e^{-l t_out} + ramp (1 - e^{-l t_in})")
    rep.line("e^{-l (t + t_out)}; 'd/full' = delivered / (activity at end of shot)")
    save(rep, "l_shot")

    rep = Report()
    rep.line("Best shot length: maximise delivered activity per cycle time")
    rep.line("t_irr + t_turn, t_turn = 60 s (load, return, unload; illustrative)")
    rows = []
    for nm, (tgt, t12) in NUC.items():
        lam = math.log(2.0) / t12
        for tt in (60.0, 600.0):
            fn = lambda ti: -model.delivered_fraction(lam, t_in, ti, t_out, ramp) / (ti + tt)
            ts = np.logspace(0, 5, 2000)
            k = int(np.argmin([fn(x) for x in ts]))
            r = minimize_scalar(fn, bounds=(ts[max(k - 1, 0)], ts[min(k + 1, len(ts) - 1)]), method="bounded")
            top = -r.fun * (r.x + tt)
            rows.append([nm, tt, r.x, r.x * lam, top])
    rep.table(["nuclide", "t_turn s", "best t_irr s", "lam t", "delivered"], rows,
              ["", ".0f", ".1f", ".3f", ".4f"])
    rep.line("lam t: the best shot is a fraction of a half-life, not saturation")
    save(rep, "l_best")

    rep = Report()
    rep.line("Capture rate per target atom, pneumatic vs trap (Hogdahl form,")
    rep.line("sigma0 g phi_th + I0 phi_th/f; g = 1 for these 1/v nuclides)")
    pos = {"trap": spectrum("trap"), "in-core": spectrum("in-core"),
           "pneumatic": (p["phi_th"], p["f"])}
    rows = []
    for tgt in ("Al-27", "Mn-55"):
        base = rate_per_atom(tgt, *pos["trap"])
        for k, (ph, f) in pos.items():
            r = rate_per_atom(tgt, ph, f)
            rows.append([tgt, k, ph, f, r, r / base])
    rep.table(["target", "position", "phi_th", "f", "rate 1/s", "vs trap"], rows,
              ["", "", ".2e", ".1f", ".3e", ".4f"])
    save(rep, "l_rates")
    write_csv("shot", ["t_irr_s", "Al28", "Mn56"],
              [[t] + [model.delivered_fraction(math.log(2) / NUC[n][1], t_in, t, t_out, ramp) for n in NUC]
               for t in np.logspace(0, 4.5, 60)])


if __name__ == "__main__":
    main()
