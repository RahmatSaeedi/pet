"""WE 12-4 (N): ramp insertion response - the benchmark slow ramp.

TECDOC-643 slow reactivity insertion for the LEU core: critical at 1 W,
ramp of 0.09 $/s; the problem inserts -10 $ in 0.5 s starting 25 ms after
the power reaches the problem level 12 MW (published problem parameters,
not setpoints of any reactor); then -10 $ in
0.5 s (problem definition, tag b). Six-group point kinetics WITHOUT
feedback with the HRR families. Compared with the published ANL results
(with feedback). Sensitivity: the same problem with the ENDF/B-VIII.0 and
Keepin data sets (same Lambda, ramp in each set's dollars).
"""
from __future__ import annotations

from common import beta_eff, data, endf8, hrr, keepin, model, spec
from homayoun.report import Report, write_csv


def run(k, b, npts=4001):
    return model.benchmark_transient(
        k, b, spec("tr_initial_power"), spec("tr_slow_ramp_leu"), None,
        spec("tr_trip_power"), spec("tr_trip_delay"), spec("tr_scram_worth"),
        spec("tr_scram_time"), t_end=20.0, npts=npts)


# [start: solve]
def solve():
    base = run(hrr(), beta_eff())
    alt = [(k.name, run(k, k.beta)) for k in (endf8(), keepin())]
    anl = data.reg("hrr_kin12.anl_slow_leu")
    rho_lvl = spec("tr_slow_ramp_leu") * base.t_level   # $ at 12 MW level
    return base, alt, anl, rho_lvl
# [end: solve]


def main():
    b, alt, anl, rho_lvl = solve()
    r = Report()
    r.line("LEU slow ramp 0.09 $/s from 1 W, no feedback (HRR families)")
    r.table(["quantity", "this model", "ANL (feedback)"],
            [["time to 12 MW (problem level), s", b.t_level, anl["trip_s"]],
             ["minimum period, s", b.min_period, anl["min_period_s"]],
             ["peak power, MW", b.p_peak / 1e6, anl["p_peak_MW"]],
             ["time of peak, s", b.t_peak, anl["t_peak_s"]],
             ["energy to 12 MW level, MJ", b.e_level / 1e6, anl["e_trip_MJ"]],
             ["energy to peak, MJ", b.e_peak / 1e6, anl["e_peak_MJ"]]],
            ["s", ".4g", ".4g"])
    r.kv("inserted reactivity at 12 MW", rho_lvl, ".4f", "$")
    # the reactivity falls by 20 $/s at the peak, so its value there needs a
    # finer time grid than the power itself
    r.kv("net reactivity at peak", run(hrr(), beta_eff(), 80001).rho_peak_dollar,
         ".3f", "$")
    r.line()
    r.line("Same problem with the U-235 data sets")
    r.table(["set", "t 12 MW s", "peak MW", "E peak MJ"],
            [[n, t.t_level, t.p_peak / 1e6, t.e_peak / 1e6] for n, t in alt],
            ["s", ".4g", ".4g", ".4g"])
    r.save("companion/ch12/expected/we4_ramp.txt")
    write_csv("diagrams/data/ch12-slow.csv", ["t", "p", "rho"],
              [[t, max(p, 1e-30) / 1e6, x] for t, p, x in zip(b.t, b.p, b.rho)
               if t >= 0.0][::4])


if __name__ == "__main__":
    main()
