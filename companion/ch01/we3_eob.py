"""WE 1-3 (A): required EOB F-18 activity for one injection at 14:00 at
hospital B, through every stage of the chain (eq-ch01-chain-back).

The EOB time is chosen so that the activity arrives at hospital B one hour
before the injection (a waiting stage), as a dispatcher would plan it.
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model, T_HALF_F18 as TH
from homayoun.decay import Stage, back_calculate, chain_factor, chain_table
from homayoun.report import Report, write_csv

T_INJ = inputs.hhmm(data.reg("ch01_teaching.we3_injection_time"))   # A-018
WAIT = float(data.reg("ch01_teaching.we3_wait_min"))                # A-018


# [start: solve]
def stages():
    km, t_tr, _ = data.reg("hospitals.h_b")
    s = inputs.stages_eob_to_release()
    s += [Stage("pack+dispatch", data.reg("fdg.dispatch_min")),
          Stage("transport", t_tr),
          Stage("wait", WAIT),
          Stage("syringe residual", 0.0, data.reg("fdg.syringe_eff"))]
    return s


def solve():
    a_inj = data.reg("fdg.admin_activity_MBq")
    st = stages()
    phi = chain_factor(st, TH)
    a_eob = back_calculate(a_inj, st, TH)
    t_total = sum(x.duration for x in st)
    eta_all = math.prod(x.yield_ for x in st)
    return a_inj, st, phi, a_eob, t_total, eta_all
# [end: solve]


def real_day():
    """The same chain on a day that did not follow the plan (register A-018).
    The injection time stays fixed, so the wait takes what the road leaves."""
    a0, ndc, t_qc, t_road = data.reg("ch01_teaching.we3_real_day")
    t_s = data.reg("fdg.synthesis_min")
    used = data.reg("fdg.transfer_min") + t_s + t_qc + data.reg("fdg.dispatch_min") + t_road
    st_plan = stages()
    t_total = sum(x.duration for x in st_plan)
    st = [st_plan[0],
          Stage("synthesis", t_s, model.to_decay_corrected(ndc, t_s, TH)),
          Stage("dispense+QC", t_qc, data.reg("fdg.qc_eff")),
          st_plan[3], Stage("transport", t_road), Stage("wait", t_total - used),
          st_plan[-1]]
    return a0, st


def main():
    a_inj, st, phi, a_eob, t_total, eta_all = solve()
    t_eob = T_INJ - t_total
    r = Report()
    r.line("Chain for one injection of "
           f"{a_inj:.0f} MBq at {inputs.clock(T_INJ)}, hospital B")
    r.line()
    tab = []
    t = t_eob
    for (name, tc, a), s in zip(chain_table(a_eob, st, TH), st):
        t += s.duration
        tab.append([name, s.duration, s.yield_, inputs.clock(t), a])
    r.table(["stage", "t_i min", "eta_i", "ends at", "A after MBq"], tab,
            ["s", ".0f", ".3f", "s", ".1f"])
    r.line()
    r.kv("total time T", t_total, ".0f", "min")
    r.kv("decay factor exp(-lambda T)", math.exp(-math.log(2) / TH * t_total), ".4f")
    r.kv("product of yields", eta_all, ".4f")
    r.kv("chain factor Phi", phi, ".4f")
    r.kv("EOB time", inputs.clock(t_eob))
    r.kv("required A_EOB", a_eob, ".0f", "MBq")
    r.kv("A_EOB / A_inj", a_eob / a_inj, ".2f")
    r.kv("share lost to decay", 1 - math.exp(-math.log(2) / TH * t_total) , ".3f")
    r.line()
    a0, st2 = real_day()
    r.line(f"A real day: {a0:.0f} MBq at {inputs.clock(t_eob)}, then forward")
    tab, t = [], t_eob
    for (name, tc, a), s in zip(chain_table(a0, st2, TH), st2):
        t += s.duration
        tab.append([name, s.duration, s.yield_, inputs.clock(t), a])
    r.table(["stage", "t_i min", "eta_i", "ends at", "A after MBq"], tab,
            ["s", ".0f", ".3f", "s", ".1f"])
    got = tab[-1][-1]
    r.kv("injected / wanted", got / a_inj, ".3f")
    r.kv("A_EOB that would have given the dose", a0 * a_inj / got, ".0f", "MBq")
    late = sum(s.duration for s in st2[:5]) - sum(s.duration for s in st[:5])
    r.kv("arrival later than planned by", late, ".0f", "min")
    r.kv("  loss if the wait did not absorb it",
         100 * (1 - math.exp(-math.log(2) / TH * late)), ".1f", "%")
    r.kv("price of one hour of planned wait",
         100 * (math.exp(math.log(2) / TH * WAIT) - 1), ".0f", "%")
    r.save("companion/ch01/expected/we3_eob.txt")

    # staircase for the figure: (minutes after EOB, activity MBq)
    lam = math.log(2) / TH
    pts, t, a = [[0.0, a_eob]], 0.0, a_eob
    for s in st:
        for k in range(1, 11):          # decay inside the stage
            pts.append([t + s.duration * k / 10, a * math.exp(-lam * s.duration * k / 10)])
        t += s.duration
        a = a * math.exp(-lam * s.duration)
        if s.yield_ < 1.0:              # the step of the loss, at the stage end
            a *= s.yield_
            pts.append([t, a])
    write_csv("diagrams/data/ch01-chain.csv", ["t", "A"], pts)
    marks = []
    t = 0.0
    for s in st:
        t += s.duration
        marks.append([t])
    write_csv("diagrams/data/ch01-chain-marks.csv", ["t"], marks)


if __name__ == "__main__":
    main()
