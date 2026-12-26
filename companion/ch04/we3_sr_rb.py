"""WE 4-3 (A): Sr-82/Rb-82 ingrowth timescale.

Secular equilibrium (Sr-82 25.35 d, Rb-82 1.2575 min): after a complete
elution the Rb-82 on the column regrows as 1 - exp(-(l2 - l1) t). The
program gives the regrowth times, the equilibrium ratio, the decay of the
eluate on its way to the patient, and the steady state of a constant-flow
elution (removal rate constant k).
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model
from homayoun.report import Report, write_csv

L1 = inputs.lam_of("Sr-82", "min")
L2 = inputs.lam_of("Rb-82", "min")


# [start: solve]
def solve():
    fracs = [0.50, 0.90, 0.95, 0.99]
    t_f = [model.time_to_fraction(L1, L2, f) for f in fracs]
    ratio = model.equilibrium_ratio(L1, L2)       # A2/A1 at equilibrium
    tau = data.reg("gen_sr82.transit_s") / 60.0            # min
    transit = math.exp(-L2 * tau)                          # decay in the line
    # constant-flow elution: removal rate constant k (1/min); share of the
    # Rb-82 production that leaves the column, k / (l2 + k)
    ks = list(data.reg("gen_sr82.removal_rate_scan_per_min"))   # A-070
    flow = [(k, k / (L2 + k), model.steady_column(1.0, L2, k)) for k in ks]
    # Sr-82 decay over a 60-day label life: Rb-82 per elution falls with it
    life = data.reg("gen_sr82.label_expiry_days") * 1440.0
    left = math.exp(-L1 * life)
    return fracs, t_f, ratio, tau, transit, flow, left
# [end: solve]


def main():
    fracs, t_f, ratio, tau, transit, flow, left = solve()
    r = Report()
    r.kv("lambda_1 (Sr-82)", L1, ".4e", "1/min")
    r.kv("lambda_2 (Rb-82)", L2, ".4f", "1/min")
    r.kv("lambda_2 / lambda_1", L2 / L1, ".0f")
    r.kv("mean life of Rb-82, 1/lambda_2", 1 / L2, ".3f", "min")
    r.kv("equilibrium ratio A2/A1 - 1", ratio - 1, ".2e")
    r.line()
    r.table(["regrowth to", "time min", "time s"],
            [[f"{100 * f:.0f} %", t, 60 * t] for f, t in zip(fracs, t_f)],
            ["s", ".2f", ".0f"])
    r.line()
    r.kv("transit time to the patient", 60 * tau, ".0f", "s")
    r.kv("fraction left after transit", transit, ".3f")
    r.line()
    r.line("Constant-flow elution, removal rate constant k:")
    r.table(["k 1/min", "share removed", "A2 on column / A1"],
            [[k, s, a] for k, s, a in flow], [".1f", ".3f", ".3f"])
    r.line()
    r.kv("Sr-82 left at the 60-day label life", left, ".3f")
    r.save("companion/ch04/expected/we3_sr_rb.txt")

    pts = [[t / 10, float(model.approach_fraction(L1, L2, t / 10))]
           for t in range(0, 151)]
    write_csv("diagrams/data/ch04-sr-rb.csv", ["t", "f"], pts)


if __name__ == "__main__":
    main()
