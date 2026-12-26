"""WE 12-6 (N): the benchmark fast ramps without feedback.

TECDOC-643 fast reactivity insertions for the LEU core: 1.50 $ and 1.35 $
in 0.5 s from 1 W, problem level 12 MW, 25 ms delay, -10 $ in 0.5 s (problem
definition, tag b). Six-group point kinetics without feedback against the
published ANL results with feedback (Table 29). Sensitivity of the 1.50 $
case to beta_eff and Lambda (A-228) and to the data set. Writes P(t).
"""
from __future__ import annotations

import numpy as np

from common import beta_eff, data, endf8, hrr, keepin, model, spec
from homayoun.report import Report, write_csv


def run(k, b, dollars):
    T = spec("tr_fast_ramp_time")
    return model.benchmark_transient(
        k, b, spec("tr_initial_power"), dollars / T, dollars,
        spec("tr_trip_power"), spec("tr_trip_delay"), spec("tr_scram_worth"),
        spec("tr_scram_time"), t_end=1.5)


# [start: solve]
def solve():
    k = hrr()
    res = {d: run(k, beta_eff(), d) for d in spec("tr_fast_ramps_leu")}
    anl = {1.50: data.reg("hrr_kin12.anl_fast_leu_150"),
           1.35: data.reg("hrr_kin12.anl_fast_leu_135")}
    db, dl = data.reg("ch12.sens_rel")
    sens = []
    kb = model.make_set("b", k.b * (1 + db), k.lam, k.Lam)
    kl = model.make_set("l", k.beta_i, k.lam, k.Lam * (1 + dl))
    for name, kk in (("beta_eff +5 %", kb), ("Lambda +10 %", kl),
                     ("ENDF/B-VIII.0 set", endf8()), ("Keepin set", keepin())):
        sens.append((name, run(kk, beta_eff(), 1.50)))
    own = [(kk.name, 1.50 * beta_eff() / kk.beta, run(kk, kk.beta, 1.50))
           for kk in (endf8(), keepin())]
    return res, anl, sens, own
# [end: solve]


def main():
    res, anl, sens, own = solve()
    r = Report()
    for d, t in res.items():
        a = anl[round(d, 2)]
        r.line(f"LEU ramp {d:.2f} $ in 0.5 s from 1 W, no feedback")
        r.table(["quantity", "this model", "ANL (feedback)"],
                [["time to 12 MW (problem level), s", t.t_level, a["trip_s"]],
                 ["minimum period, ms", t.min_period * 1e3, a["min_period_s"] * 1e3],
                 ["peak power, MW", t.p_peak / 1e6, a["p_peak_MW"]],
                 ["time of peak, s", t.t_peak, a["t_peak_s"]],
                 ["energy to peak, MJ", t.e_peak / 1e6, a["e_peak_MJ"]],
                 ["net reactivity at peak, $", t.rho_peak_dollar, "-"]],
                ["s", ".4g", ".4g"])
        r.line()
    r.line("Sensitivity of the 1.50 $ case (no feedback; ramp in book $)")
    r.table(["case", "t 12 MW s", "min T ms", "peak MW", "E MJ"],
            [[n, t.t_level, t.min_period * 1e3, t.p_peak / 1e6, t.e_peak / 1e6]
             for n, t in sens], ["s", ".4g", ".4g", ".4g", ".4g"])
    r.line()
    r.line("The two U-235 sets again: the 1.50 book $ (1091 pcm) are more of their")
    r.line("own dollars; with 1.50 of its OWN dollars each gives")
    r.table(["set", "1.50 book $ = own $", "peak MW at 1.50 own $"],
            [[n, d, t.p_peak / 1e6] for n, d, t in own], ["s", ".3f", ".4g"])
    r.save("companion/ch12/expected/we6_fast_ramp.txt")
    a, b = res[1.50], res[1.35]
    grid = np.linspace(0.0, 1.0, 501)
    write_csv("diagrams/data/ch12-fast.csv", ["t", "p150", "p135"],
              [[g, np.interp(g, a.t, a.p) / 1e6, np.interp(g, b.t, b.p) / 1e6]
               for g in grid])


if __name__ == "__main__":
    main()
