"""WE 14-11 (G): a decision record for the teaching operating pattern.

Three patterns with the same discharge burnup (50 %) and outage (7 d):
  A  the benchmark step (5 %, 40.14 FPD),
  B  a cycle stretched so that cycle + outage is a whole number of weeks,
  C  half the benchmark step (2.5 %, 20.07 FPD).
Metrics computed from the chapter's models: days without power per year,
outages per year, reactivity swing per cycle (= excess needed at BOC above
the EOC margin, linear loss 48.4 pcm per FPD), fuel cost per MWd and spent
elements per MWd (equal for all three: the discharge burnup is the same).
Scores: linear 0 (worst) ... 10 (best) between the options; a criterion that
does not vary scores 5 for every option and carries no information.
Weights: A-270 (a teaching proposal, not the owner's decision).
"""
from __future__ import annotations

import math

import common as c
from homayoun.report import Report
from l_burnup import energy_inputs, units_table
from l_cycle import hrr_cycle
from we5_elements import solve as elements
from we6_cost import solve as cost


def metrics(cyc, fpd):
    period = fpd + cyc["outage"]
    per_year = 365.25 / period
    return dict(fpd=fpd, per_year=per_year,
                down=per_year * cyc["outage"],
                swing=1e5 * cyc["slope"] * fpd)


def score(values, best_low=True):
    lo, hi = min(values), max(values)
    if hi - lo < 1e-9 * max(1.0, abs(hi)):
        return [5.0] * len(values)
    return [10 * ((hi - v) if best_low else (v - lo)) / (hi - lo) for v in values]


# [start: solve]
def solve():
    e = energy_inputs()
    cyc = hrr_cycle(e, units_table(e))
    weeks = math.ceil((cyc["fpd"] + cyc["outage"]) / 7.0)
    opts = {"A benchmark": metrics(cyc, cyc["fpd"]),
            "B whole weeks": metrics(cyc, 7.0 * weeks - cyc["outage"]),
            "C half step": metrics(cyc, cyc["fpd"] / 2)}
    eur_mwd = cost()["base"]["mean"]
    el = elements()
    el_per_mwd = el["phys"] / el["mwd"]
    names = list(opts)
    crit = {
        "supply_continuity": score([opts[n]["down"] for n in names]),
        "fuel_cost": score([eur_mwd for _ in names]),
        "spent_fuel": score([el_per_mwd for _ in names]),
        "peaking_margin": score([opts[n]["swing"] for n in names]),
        "simplicity": score([opts[n]["per_year"] for n in names]),
    }
    w = c.reg14("decision_weights")
    total = {n: sum(w[k] * crit[k][i] for k in crit)
             for i, n in enumerate(names)}
    return dict(opts=opts, crit=crit, w=w, total=total, names=names,
                eur_mwd=eur_mwd, el_per_mwd=el_per_mwd)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("WE 14-11: operating-pattern decision record (teaching)")
    r.table(["option", "FPD", "cycles/a", "days down/a", "swing pcm"],
            [[n, o["fpd"], o["per_year"], o["down"], o["swing"]]
             for n, o in s["opts"].items()], ["s", ".2f", ".3f", ".1f", ".0f"])
    r.kv("fuel cost (all options)", s["eur_mwd"], ".1f", "EUR/MWd")
    r.kv("spent elements per MWd (all)", s["el_per_mwd"], ".5f")
    r.line()
    r.table(["criterion", "weight", *[n.split()[0] for n in s["names"]]],
            [[k, s["w"][k], *v] for k, v in s["crit"].items()],
            ["s", ".2f", ".1f", ".1f", ".1f"])
    r.table(["option", "weighted score"],
            [[n, t] for n, t in s["total"].items()], ["s", ".3f"])
    r.line()
    r.line("Weight moved from supply_continuity to peaking_margin")
    crit, w, names = s["crit"], s["w"], s["names"]
    rows = []
    for dw in (0.0, 0.05, 0.10, 0.20):
        ww = dict(w, supply_continuity=w["supply_continuity"] - dw,
                  peaking_margin=w["peaking_margin"] + dw)
        rows.append([dw, *[sum(ww[k] * crit[k][i] for k in crit)
                           for i in range(len(names))]])
    r.table(["moved", *[n.split()[0] for n in names]], rows,
            [".2f", ".3f", ".3f", ".3f"])
    i_a, i_b = 0, 1
    gap = s["total"][names[i_a]] - s["total"][names[i_b]]
    slope = ((crit["peaking_margin"][i_a] - crit["peaking_margin"][i_b])
             - (crit["supply_continuity"][i_a]
                - crit["supply_continuity"][i_b]))
    r.kv("A = B when the moved weight is", -gap / slope, ".3f")
    r.save("companion/ch14/expected/we11_record.txt")


if __name__ == "__main__":
    main()
