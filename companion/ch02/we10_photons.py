"""WE 2-10 (A): the photon budget of a study -- annihilation pairs emitted
during the acquisition per MBq injected, for six PET nuclides with teaching
uptake and acquisition times (A-028), and the injected-activity factor for
the F-18 budget, split into its two parts (eq-ch02-budget-factor):

    factor = (b_F18 / b_X)  x  (W_F18 / W_X)
             positrons per    decays in the acquisition
             decay            per unit injected activity
"""
from __future__ import annotations

import inputs
import model
from inputs import data
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    win = data.reg("pet_protocol.windows_min")
    rows = []
    for nuc, (t_up, t_acq) in win.items():
        th = data.half_life(nuc, "s")
        w = model.window_weight(th, 60 * t_up, 60 * t_acq)      # s
        b = inputs.beta_plus(nuc)
        rows.append([nuc, t_up, t_acq, b, w * 1e6, w * b * 1e6])
    b0, w0 = rows[0][3], rows[0][4]                              # F-18
    up0 = win["F-18"][0]
    for x in rows:
        tot, pf, tf = model.budget_factor(b0, w0, x[3], x[4])
        lam_f = 0.6931471805599453 / data.half_life("F-18", "min")
        lam_x = 0.6931471805599453 / data.half_life(x[0], "min")
        inst = pf * 2.718281828459045 ** (-lam_f * up0 + lam_x * up0)
        x += [pf, tf, tot, f"{inst:.2f}" if x[1] == up0 else "-"]
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.table(["nuclide", "up min", "acq min", "b+", "decays/MBq",
             "pairs/MBq"], [x[:6] for x in rows],
            ["s", "g", "g", ".4f", ".3e", ".3e"])
    r.line("decays and pairs during the acquisition per MBq injected")
    r.line()
    r.table(["nuclide", "b_F/b_X", "W_F/W_X", "A x F-18", "rate at 60 min"],
            [[x[0], x[6], x[7], x[8], x[9]] for x in rows],
            ["s", ".3f", ".3f", ".2f", "s"])
    r.line("A x F-18 = injected activity for the F-18 number of pairs")
    r.line("         = (positrons per decay) x (timing) factors")
    r.line("rate at 60 min = activity factor for the same instantaneous")
    r.line("positron rate at scan start (60-min uptake protocols only)")
    r.save("companion/ch02/expected/we10_photons.txt")
    write_csv("diagrams/data/ch02-budget.csv",
              ["nuc", "pf", "tf", "tot"],
              [[x[0], x[6], x[7], x[8]] for x in rows])


if __name__ == "__main__":
    main()
