"""Lessons 4-5: EOB -> EOP -> 6-day curie, and the fission cost of a 6-day curie."""
from __future__ import annotations

import math

import common as c
from common import data, model
from homayoun.report import Report


# [start: factors]
def factors():
    th = c.T_MO_H
    rows = []
    for d in data.reg("ch27.decay_grid_hours"):
        rows.append((float(d), model.decay_factor(d, th),
                     model.eob_factor(d, th), 1.0 / model.eob_factor(d, th)))
    return rows
# [end: factors]


# [start: cost]
def cost(a6_ci_per_week: float, t_irr_d: float, delay_h: float,
         eta: float = 1.0):
    """Fission rate and power needed so that a6 six-day curies per week reach
    the end of processing, ideal recovery eta (1 = lower bound)."""
    th = c.T_MO_H
    a_eop = model.from_six_day(a6_ci_per_week, th) / eta         # Ci at EOP
    a_eob = a_eop / model.decay_factor(delay_h, th)               # Ci at EOB
    f = model.fission_rate_for_activity(a_eob * c.CI, c.Y_MO, c.LAM_MO,
                                        t_irr_d * 86400.0)
    p_mw = f / c.FPJ / 1.0e6
    fissions_week = f * 7 * 86400.0       # one batch per week, continuous
    g235 = model.mass_fissioned_g(f * t_irr_d * 86400.0, c.molar("U-235"))
    return a_eop, a_eob, f, p_mw, g235
# [end: cost]


def main():
    th = c.T_MO_H
    r = Report()
    r.line("Lesson 4: from the end of irradiation to the 6-day curie")
    r.kv("Mo-99 half-life (book, ENSDF)", th, ".3f", "h")
    r.kv("6 days = 144 h; 144 / T", 144.0 / th, ".4f")
    r.kv("2^(-144/T): 6-day / EOP", model.decay_factor(144.0, th), ".5f")
    r.kv("EOP / 6-day", 1.0 / model.decay_factor(144.0, th), ".4f")
    r.line()
    r.table(["delay h", "EOP->EOB", "6d/EOB", "EOB/6d"],
            [list(x) for x in factors()], [".0f", ".4f", ".4f", ".3f"])
    r.line("delay = time from end of irradiation (EOB) to end of processing")
    r.line()
    r.kv("loss in one hour (book T)", model.loss_per_hour(th) * 100, ".3f", "%")
    r.kv("loss in one hour (NEA T = 66 h)", model.loss_per_hour(c.NEA_T_MO_H) * 100, ".3f", "%")
    r.kv("loss in one day (book T)", (1 - model.decay_factor(24, th)) * 100, ".2f", "%")
    r.kv("loss in one day (NEA T = 66 h)", (1 - model.decay_factor(24, c.NEA_T_MO_H)) * 100, ".2f", "%")
    r.kv("raise EOP to offset one day (book)", model.extra_day_increase(th) * 100, ".2f", "%")
    r.kv("raise EOP to offset one day (NEA)", model.extra_day_increase(c.NEA_T_MO_H) * 100, ".2f", "%")
    r.save("companion/ch27/expected/l_sixday.txt")

    r = Report()
    r.line("Lesson 5: fission cost of 1 six-day curie per week (ideal recovery)")
    rows = []
    for t in (3.0, 5.0, 7.0):
        for dl in (0.0, c.DELAY_H):
            a_eop, a_eob, f, p, g = cost(1.0, t, dl)
            rows.append((t, dl, a_eop, a_eob, f, p * 1000.0, g * 1000.0))
    r.table(["T d", "delay h", "EOP Ci", "EOB Ci", "F 1/s", "P kW", "U-235 mg"],
            [list(x) for x in rows],
            [".0f", ".0f", ".3f", ".3f", ".3e", ".3f", ".3f"])
    r.line("per 1 six-day curie per week; P = fission power in the targets;")
    r.line("U-235 mg = fissioned during one irradiation of length T")
    r.save("companion/ch27/expected/l_cost.txt")


if __name__ == "__main__":
    main()
