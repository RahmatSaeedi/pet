"""WE 18-3 (A): delayed response of a rhodium SPND - a 20 % flux step, a
flux drop to zero, and the one-exponential dynamic compensation
i + (1/lambda_1) di/dt.

    python companion/ch18/we3_spnd.py
"""
import math

import numpy as np

from common import Report, model, save
from l_spnd import rhodium


# [start: compensate]
def compensated(t: float, rh: "model.Rhodium", h: float = 1e-3) -> float:
    """Estimate of the relative flux from the current of a 0 -> 1 step:
    i + (1/lambda_1) di/dt (central difference). Exact for one exponential."""
    i = float(model.spnd_step(t, rh))
    up = float(model.spnd_step(t + h, rh))
    dn = float(model.spnd_step(t - h, rh))
    di = (up - dn) / (2 * h)
    return i + di / rh.lam1
# [end: compensate]


def main() -> None:
    rep = Report()
    rh = rhodium()
    step = 0.20
    rep.line("Flux step from 1.00 to 1.20 at t = 0 (relative units)")
    rep.kv("prompt jump of the reading", 1 + step * rh.p_prompt, ".4f")
    rows = []
    for t in (10.0, 30.0, 60.0, 136.1, 178.9, 300.0, 820.1):
        g = float(model.spnd_step(t, rh))
        rows.append([t, 1 + step * g, g])
    rep.table(["t s", "reading", "share of step"], rows, [".1f", ".4f", ".4f"])
    rep.line()
    no_iso = model.Rhodium(rh.lam1, rh.lam2, 0.0, rh.b_it, rh.p_prompt)
    rep.line("Hand formula without the isomer: t_f = ln((1-p_p)/(1-f))/lambda_1")
    rows = []
    for f in (0.90, 0.99):
        hand = math.log((1 - rh.p_prompt) / (1 - f)) / rh.lam1
        rows.append([f, hand, model.time_to_fraction(model.spnd_step, f, no_iso),
                     model.time_to_fraction(model.spnd_step, f, rh)])
    rep.table(["f", "hand s", "no iso s", "with iso s"], rows,
              [".2f", ".1f", ".1f", ".1f"])
    rep.line()
    rep.line("Flux drops from 1 to 0 at t = 0: remaining reading")
    rows = []
    for t in (1.0, 60.0, 120.0, 300.0, 600.0, 900.0):
        rows.append([t, float(model.spnd_drop(t, rh)), float(model.spnd_drop(t, no_iso))])
    rep.table(["t s", "with iso", "no iso"], rows, [".0f", ".5f", ".5f"])
    t1 = model.time_to_fraction(lambda x, r: 1 - model.spnd_drop(x, r), 0.99, rh)
    rep.kv("time until the reading < 1 % (with iso)", t1, ".1f", "s")
    rep.line()
    rep.line("Dynamic compensation i + (1/lambda_1) di/dt for a 0 -> 1 step")
    rows = []
    for t in (5.0, 30.0, 60.0, 120.0, 300.0, 600.0):
        rows.append([t, float(model.spnd_step(t, rh)), compensated(t, rh),
                     compensated(t, no_iso)])
    rep.table(["t s", "raw", "comp. with iso", "comp. no iso"], rows,
              [".0f", ".4f", ".4f", ".4f"])
    save(rep, "we3_spnd")


if __name__ == "__main__":
    main()
