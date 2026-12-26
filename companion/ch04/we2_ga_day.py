"""WE 4-2 (N): Ge-68/Ga-68 ingrowth and an elution schedule for a PET day.

A Ga-68 day of the Homayoun PET centre: patients injected from 08:00 every
45 min on one scanner (Chapter 1's day). The column is in equilibrium at the
start of the day. Each elution makes one labelled batch (elution, labelling,
QC); every patient takes a dose from the newest batch that still holds
enough. The program compares fixed schedules with the best schedule found by
exhaustive search on a 15-minute grid, at the start of the generator's life
and nine months later.
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model, clock, hhmm
from homayoun.report import Report, write_csv

L1 = inputs.lam_of("Ge-68", "min")
L2 = inputs.lam_of("Ga-68", "min")
DAY = 1440.0


# [start: solve]
def run(a1, elutions):
    dur, y_dc, eta_post, a_inj = inputs.ga_chain()
    eta = data.reg("gen_ge68.eta_el")
    served, batches = model.plan_day(a1, L1, L2, eta, dur, y_dc, eta_post,
                                     a_inj, inputs.ga_injection_times(),
                                     elutions)
    return served, batches


def best(a1):
    dur, y_dc, eta_post, a_inj = inputs.ga_chain()
    eta = data.reg("gen_ge68.eta_el")
    return model.best_schedule(a1, L1, L2, eta, dur, y_dc, eta_post, a_inj,
                               inputs.ga_injection_times(),
                               inputs.elution_grid(), max_elutions=3)


def solve():
    a_cal = data.reg("gen_ge68.a_cal_GBq") * 1000          # MBq
    days_9m = 9 * 365.25 / 12
    out = {}
    for tag, a1 in (("start of life", a_cal),
                    ("after 9 months", model.column_at_day_start(
                        a_cal, L1, days_9m * DAY))):
        fixed = {"one elution 07:15": [hhmm("07:15")],
                 "two: 07:15, 10:15": [hhmm("07:15"), hhmm("10:15")]}
        res = {k: run(a1, v) for k, v in fixed.items()}
        s, el, bt = best(a1)
        res["best (search)"] = (s, bt)
        out[tag] = (a1, res, el)
    return out
# [end: solve]


def main():
    dur, y_dc, eta_post, a_inj = inputs.ga_chain()
    inj = inputs.ga_injection_times()
    r = Report()
    r.line(f"Ga-68 day: {len(inj)} patients, injections "
           f"{clock(inj[0])} to {clock(inj[-1])} every "
           f"{data.reg('ga68.injection_interval_min'):.0f} min; "
           f"{a_inj:.0f} MBq each")
    r.line(f"Chain: elution {dur[0]:.0f} + labelling {dur[1]:.0f} + QC "
           f"{dur[2]:.0f} min; yield (dc) {y_dc:.2f}; to patient "
           f"{eta_post:.2f}")
    r.line(f"Elution efficiency {data.reg('gen_ge68.eta_el'):.2f}; "
           "column in equilibrium at the start of the day")
    r.kv("drawn per dose at injection, a/eta_p", a_inj / eta_post, ".1f", "MBq")
    r.kv("first dose cost w0 (eq-ch04-dose-cost)",
         a_inj / eta_post * math.exp(L2 * 5.0), ".1f", "MBq")
    r.kv("growth of a dose cost per 45 min", math.exp(L2 * 45), ".3f")
    out = solve()
    for tag, (a1, res, el) in out.items():
        r.line()
        r.line(f"--- {tag}: Ge-68 on the column {a1:.0f} MBq")
        rows = []
        for name, (served, batches) in res.items():
            rows.append([name, len(batches), len(served),
                         sum(x.a_rel for x in batches)])
        r.table(["schedule", "elutions", "served", "released MBq"], rows,
                ["s", "d", "d", ".0f"])
        r.line("best schedule, batch by batch:")
        served, batches = res["best (search)"]
        tab = [[clock(e), clock(x.t_rel), x.a_rel, len(x.patients),
                ", ".join(clock(p) for p in x.patients)]
               for e, x in zip(el, batches)]
        r.table(["elute", "release", "A_rel MBq", "n", "patients"], tab,
                ["s", "s", ".0f", "d", "s"])
    r.save("companion/ch04/expected/we2_ga_day.txt")

    # figure: Ga-68 on the column over the best day at start of life
    a1, res, el = out["start of life"]
    t0 = hhmm("06:00")
    eta = data.reg("gen_ge68.eta_el")
    a2_0 = model.column_equilibrium(a1, L1, L2)
    eluted, grid = model.simulate_column(a1, a2_0, L1, L2, [e - t0 for e in el],
                                         eta, hhmm("18:00") - t0, n_grid=720)
    write_csv("diagrams/data/ch04-sawtooth.csv", ["t", "A2"],
              [[(t + t0) / 60, a2] for t, _, a2 in grid])
    write_csv("diagrams/data/ch04-sawtooth-inj.csv", ["t"],
              [[x / 60] for x in inputs.ga_injection_times()])


if __name__ == "__main__":
    main()
