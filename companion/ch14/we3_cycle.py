"""WE 14-3 (A): U-235 consumption per MWd and the length of the HRR cycle.

Hand steps: fissions per MWd from the benchmark 3.1e10 fission/J; grams
fissioned; U-235 destroyed with alpha and the U-235 share of fissions from
the ANL EOL neutron balance; U-235 of the core (21 + 4 x 17/23 element
equivalents) times the benchmark 5 % step; energy and full-power days.
Sensitivity: the alpha/share basis and the burnup step.
"""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report
from l_burnup import energy_inputs


# [start: solve]
def solve():
    e = energy_inputs()
    core = c.m235_core()                       # g U-235 in the core
    step = float(data.reg("hrr_cycle14.burnup_step_pct"))
    p_mw = float(data.reg("hrr.power"))
    cases = {}
    for name, g in (("thermal alpha, all U-235", e["g_all235"]),
                    ("spectrum alpha, all U-235", e["g_spec"]),
                    ("ANL EOL balance", e["g_bal"])):
        mwd = step / 100 * core / g
        cases[name] = (g, mwd, mwd / p_mw)
    steps = []
    for s in (4.0, 5.0, 6.0):
        mwd = s / 100 * core / e["g_bal"]
        steps.append((s, mwd, mwd / p_mw))
    return e, core, step, cases, steps
# [end: solve]


def main():
    e, core, step, cases, steps = solve()
    r = Report()
    r.line("WE 14-3: U-235 per MWd and cycle length of the HRR")
    r.kv("fissions per MWd", e["fpd"], ".4e")
    r.kv("U-235 fissioned per MWd", e["g_fiss"], ".4f", "g")
    r.kv("alpha (EOL balance)", e["alpha_bal"], ".4f")
    r.kv("U-235 share of fissions (EOL)", e["f235"], ".4f")
    r.kv("U-235 destroyed per MWd", e["g_bal"], ".4f", "g")
    r.kv("U-235 in the core", core, ".1f", "g")
    r.kv("burnup step per cycle", step, ".0f", "%")
    r.line()
    r.table(["basis", "g/MWd", "MWd/cycle", "FPD"],
            [[k, *v] for k, v in cases.items()], ["s", ".4f", ".1f", ".2f"])
    r.line()
    r.table(["step %", "MWd/cycle", "FPD"], [list(x) for x in steps],
            [".0f", ".1f", ".2f"])
    r.save("companion/ch14/expected/we3_cycle.txt")


if __name__ == "__main__":
    main()
