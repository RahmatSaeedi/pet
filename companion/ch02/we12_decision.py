"""WE 2-12 (G/E): decision record for the scanner purchase of the Homayoun
PET centre and its interface to tracer supply. Options: two short-axial-FOV
TOF scanners (A), one short + one long (B), two long (C). Weighted-sum
scores with teaching weights and relative costs (scanner_choice, A-029).
"""
from __future__ import annotations

import model
import we4_lafov
from inputs import data
from homayoun.report import Report

OPTIONS = {"A 2 x SAFOV": ["safov", "safov"],
           "B SAFOV + LAFOV": ["safov", "lafov"],
           "C 2 x LAFOV": ["lafov", "lafov"]}


def per_type():
    """slot (min), activity (MBq) of each scanner type from WE 2-4 (S0, S3)."""
    _, _, out = we4_lafov.solve()
    s0, s3 = out[0], out[3]
    return {"safov": (s0[4], s0[2]), "lafov": (s3[4], s3[2])}


# [start: solve]
def solve():
    typ = per_type()
    cost = data.reg("scanner_choice.relative_capex")
    w = data.reg("scanner_choice.weights")
    demand, share = we4_lafov.demand_per_day()
    h, av = data.reg("pet.day_hours"), data.reg("pet.availability")
    c_e = data.reg("dose_coeff.fdg_icrp128")
    raw = {}
    for opt, kinds in OPTIONS.items():
        caps = [model.capacity_per_scanner(h, av, typ[k][0]) for k in kinds]
        served = min(sum(caps), round(demand))
        a_mean = sum(c * typ[k][1] for c, k in zip(caps, kinds)) / sum(caps)
        rate = sum(1.0 / typ[k][0] for k in kinds)        # patients per min
        n_fdg = round(served * share)
        eob = we4_lafov.daily_fdg(n_fdg, 1.0 / rate, a_mean / 1000.0)
        raw[opt] = {"capex": sum(cost[k] for k in kinds),
                    "throughput": served, "tracer_demand": eob,
                    "patient_dose": model.effective_dose(c_e, a_mean),
                    "flexibility": min(caps)}
    better = {"capex": False, "throughput": True, "tracer_demand": False,
              "patient_dose": False, "flexibility": True}
    norm = {c: model.normalize({o: raw[o][c] for o in raw}, better[c])
            for c in better}
    scores = {o: {c: norm[c][o] for c in better} for o in raw}
    total = model.weighted_scores(scores, w)
    return raw, total, w
# [end: solve]


def switch_weight(raw_total_fn, w):
    """Smallest capex weight (others rescaled) at which option A wins."""
    for k in range(0, 101):
        wc = k / 100
        rest = 1 - w["capex"]
        w2 = {c: (wc if c == "capex" else v * (1 - wc) / rest)
              for c, v in w.items()}
        tot = raw_total_fn(w2)
        if max(tot, key=tot.get).startswith("A"):
            return wc
    return None


def main():
    raw, total, w = solve()
    r = Report()
    r.table(["option", "capex", "pat/d", "A_EOB GBq", "E mSv", "1 down"],
            [[o, v["capex"], v["throughput"], v["tracer_demand"],
              v["patient_dose"], v["flexibility"]] for o, v in raw.items()],
            ["s", ".1f", "d", ".1f", ".2f", "d"])
    r.line("capex relative to one SAFOV; 1 down = patients/d of the weaker")
    r.line("scanner alone (resilience)")
    r.line()
    r.table(["criterion", "weight"], [[k, v] for k, v in w.items()],
            ["s", ".2f"])
    r.line()
    r.table(["option", "weighted score"], [[o, s] for o, s in total.items()],
            ["s", ".3f"])
    best = max(total, key=total.get)
    r.kv("preferred with these weights", best)

    def tot_for(w2):
        better = {"capex": False, "throughput": True, "tracer_demand": False,
                  "patient_dose": False, "flexibility": True}
        norm = {c: model.normalize({o: raw[o][c] for o in raw}, better[c])
                for c in better}
        return model.weighted_scores({o: {c: norm[c][o] for c in better}
                                      for o in raw}, w2)
    r.kv("capex weight at which A wins", switch_weight(tot_for, w), ".2f")
    r.line()
    r.line("ranking against the capex weight (others rescaled)")
    rows, last = [], None
    for k in range(0, 1001):
        wc = k / 1000
        rest = 1 - w["capex"]
        w2 = {c: (wc if c == "capex" else v * (1 - wc) / rest)
              for c, v in w.items()}
        t2 = tot_for(w2)
        top = max(t2, key=t2.get)
        if top != last:
            rows.append([wc, top])
            last = top
    r.table(["from capex weight", "first option"], rows, [".3f", "s"])
    r.save("companion/ch02/expected/we12_decision.txt")


if __name__ == "__main__":
    main()
