"""WE 1-4 (A): one batch dispatched at one time to three hospitals.

Each hospital injects its patients from first_injection_after_arrival_min
after arrival, every injection_interval_min. Need at arrival from
eq-ch01-batch-sum; allocation at dispatch from eq-ch01-overfill-sum.
"""
from __future__ import annotations

import inputs
from inputs import data, model, T_HALF_F18 as TH
from homayoun.decay import chain_factor, Stage
from homayoun.report import Report

KEYS = ["h_a", "h_b", "h_c"]


# [start: solve]
def solve():
    a_inj = data.reg("fdg.admin_activity_MBq") / 1000.0      # GBq
    eta_syr = data.reg("fdg.syringe_eff")
    first = data.reg("hospitals.first_injection_after_arrival_min")
    step = data.reg("hospitals.injection_interval_min")
    rows = []
    for k in KEYS:
        km, t_tr, n = data.reg(f"hospitals.{k}")
        times = model.schedule(first, n, step)       # minutes after arrival
        need = model.batch_need(times, a_inj, 0.0, TH, eta_syr)
        rows.append((k, km, t_tr, n, need))
    needs = [x[4] for x in rows]
    trans = [x[2] for x in rows]
    alloc, total, s_act, s_need = model.dispatch_split(needs, trans, TH)
    pre = inputs.stages_eob_to_release() + [
        Stage("pack+dispatch", data.reg("fdg.dispatch_min"))]
    a_eob = total / chain_factor(pre, TH)
    return a_inj, rows, alloc, total, s_act, s_need, a_eob
# [end: solve]


def main():
    a_inj, rows, alloc, total, s_act, s_need, a_eob = solve()
    r = Report()
    r.line("One batch, three hospitals; all leave at the same dispatch time")
    r.line()
    tab = []
    for (k, km, t_tr, n, need), al, sa, sn in zip(rows, alloc, s_act, s_need):
        tab.append([k, km, t_tr, n, need, model.overfill_factor(t_tr, TH), al,
                    100 * sn, 100 * sa])
    r.table(["dest", "km", "t_tr", "pts", "need GBq", "G", "alloc GBq",
             "% need", "% alloc"], tab,
            ["s", "d", ".0f", "d", ".2f", ".2f", ".2f", ".1f", ".1f"])
    r.line()
    r.kv("total at dispatch", total, ".2f", "GBq")
    r.kv("total need at arrival", sum(x[4] for x in rows), ".2f", "GBq")
    r.kv("overall overfill", total / sum(x[4] for x in rows), ".2f")
    r.kv("required A_EOB for this batch", a_eob, ".1f", "GBq")
    far = rows[-1]
    r.kv("GBq at EOB per patient, nearest", alloc[0] / rows[0][3]
         / total * a_eob, ".2f")
    r.kv("GBq at EOB per patient, farthest", alloc[-1] / far[3]
         / total * a_eob, ".2f")
    # first and one extra (marginal) patient of each hospital, GBq at EOB
    first = data.reg("hospitals.first_injection_after_arrival_min")
    step = data.reg("hospitals.injection_interval_min")
    per_inj = a_inj / data.reg("fdg.syringe_eff") * a_eob / total
    r.line()
    r.line("EOB cost of one patient injected t minutes after dispatch (GBq)")
    tab = []
    for (k, km, t_tr, n, need) in rows:
        t1 = t_tr + first
        tx = t_tr + first + n * step
        tab.append([k, t1, per_inj * model.overfill_factor(t1, TH),
                    tx, per_inj * model.overfill_factor(tx, TH)])
    r.table(["dest", "t first", "first GBq", "t extra", "extra GBq"], tab,
            ["s", ".0f", ".2f", ".0f", ".2f"])
    # hospital C asks for more patients: at the end of its list, or in pairs
    more = data.reg("ch01_teaching.we4_extra_patients")
    k, km, t_tr, n, _ = rows[-1]

    def cost(t):
        return per_inj * model.overfill_factor(t, TH)
    now = sum(cost(t_tr + first + j * step) for j in range(n))
    late = sum(cost(t_tr + first + j * step) for j in range(n, n + more))
    pairs = sum(2 * cost(t_tr + first + j * step) for j in range((n + more) // 2))
    r.line()
    r.line(f"Hospital C with {n + more} patients instead of {n} (GBq at EOB)")
    r.kv("constant of a(t)", per_inj, ".3f", "GBq")
    r.table(["t after dispatch", "a(t)"],
            [[f"{t_tr + first + j * step:.0f}", cost(t_tr + first + j * step)]
             for j in range(n + more)], ["s", ".2f"])
    r.kv("share of C today", now, ".2f", "GBq")
    r.kv("added at the end of the list", late, ".2f", "GBq")
    r.kv("  whole batch then", a_eob + late, ".1f", "GBq")
    r.kv("all in pairs, two every 30 min", pairs, ".2f", "GBq")
    r.kv("  added", pairs - now, ".2f", "GBq")
    r.kv("  whole batch then", a_eob + pairs - now, ".1f", "GBq")
    r.save("companion/ch01/expected/we4_overfill.txt")


if __name__ == "__main__":
    main()
