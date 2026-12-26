"""WE 13-6 (N): the benchmark's fast reactivity ramps with feedback.

Problem definition (IAEA-TECDOC-643, App. G-0): critical at 1 W, 1.50 $ or
1.35 $ inserted linearly in 0.5 s. Two cases per ramp: the benchmark's
defined shutdown (10 $ in 0.5 s, 25 ms after 12 MW; a problem definition,
not a setting of any reactor) and no shutdown at all (self-limited, the
case ANL also published for 1.50 $). Compared with ANL Tables 29 and 34.
The teaching model has no boiling: the self-limited case is where it fails.
"""
from __future__ import annotations

import numpy as np

from common import (bench_scram, data, dollar, feedback, hot_channel, kin,
                    model, solver_opts, thermal, thermal_parts)
from homayoun.report import Report, write_csv


def run(k, th, fb, rd, scram, t_end):
    D = dollar()
    T = float(data.reg("hrr_kin12.tr_fast_ramp_time"))
    P0 = float(data.reg("hrr_kin12.tr_initial_power"))
    opts = solver_opts()
    opts["max_step"] = 1.0e-3
    return model.simulate(k, th, fb, P0, t_end,
                          rho_ext=model.ramp(rd * D / T, rho_max=rd * D),
                          scram=scram, **opts)


def summary(r, th):
    i = int(r.P.argmax())
    return dict(trip=r.t_trip, tp=r.t[i], Pp=r.P[i], Ep=r.E[i],
                Tmin=model.min_period(r, r.t[i]), Tf=r.Tf.max(),
                hot=hot_channel(th.Tin, r.Tf, r.Tc).max(), Eend=r.E[-1],
                net=(r.rho_ext[i] + r.rho_fb[i]) / dollar())


# [start: solve]
def solve(scale_f=1.0, scale_c=1.0, scale_h=1.0, scale_C=1.0):
    k = kin()
    th = thermal(scale_h=scale_h, scale_C=scale_C)
    fb = feedback(scale_f, scale_c)
    out = {}
    for rd in data.reg("hrr_kin12.tr_fast_ramps_leu"):
        out[(rd, "scram")] = run(k, th, fb, rd, bench_scram(), 1.2)
        out[(rd, "none")] = run(k, th, fb, rd, None, 1.2)
    return th, out
# [end: solve]


def main():
    th, out = solve()
    s = {key: summary(r, th) for key, r in out.items()}
    a150 = data.reg("hrr_kin12.anl_fast_leu_150")
    a135 = data.reg("hrr_kin12.anl_fast_leu_135")
    asl = data.reg("hrr_safety13.anl_selflimited_leu")
    rep = Report()
    rep.line("Fast ramps from 1 W in 0.5 s, model with feedback vs ANL")
    rows = []
    for rd, anl in ((1.50, a150), (1.35, a135)):
        m = s[(rd, "scram")]
        rows += [[f"{rd:.2f} $ trip s", m["trip"], anl["trip_s"]],
                 [f"{rd:.2f} $ min period ms", m["Tmin"] * 1e3,
                  anl["min_period_s"] * 1e3],
                 [f"{rd:.2f} $ peak MW", m["Pp"] / 1e6, anl["p_peak_MW"]],
                 [f"{rd:.2f} $ time of peak s", m["tp"], anl["t_peak_s"]],
                 [f"{rd:.2f} $ energy to peak MJ", m["Ep"] / 1e6,
                  anl["e_peak_MJ"]]]
    rep.line("(a) with the benchmark's defined shutdown")
    rep.table(["quantity", "model", "ANL"], rows, ["", ".4g", ".4g"])
    rep.line()
    m = s[(1.50, "none")]
    rep.line("(b) 1.50 $ without shutdown (self-limited)")
    rep.table(["quantity", "model", "ANL"],
              [["peak power MW", m["Pp"] / 1e6, asl["p_peak_MW"]],
               ["time of peak s", m["tp"], asl["t_peak_s"]],
               ["energy to peak MJ", m["Ep"] / 1e6, asl["e_peak_MJ"]],
               ["min period ms", m["Tmin"] * 1e3, asl["period_ms"]],
               ["net reactivity at peak $", m["net"], "-"],
               ["fuel node max C", m["Tf"], "-"],
               ["hot-spot clad estimate C", m["hot"], asl["clad_max_C"]]],
              ["", ".4g", ".4g"])
    rep.line()
    rep.line("Mean clad surface heat flux hA (T_f - T_c)/A, 1.50 $, no "
             "shutdown")
    rn = out[(1.50, "none")]
    A = thermal_parts()["area"]
    q = th.hA * (rn.Tf - rn.Tc) / A
    i, j = int(rn.P.argmax()), int(q.argmax())
    T0f, T0c = model.steady_temps(10.0e6, th)
    rep.kv("heated area", A, ".2f", "m2")
    rep.kv("at the power peak", q[i] / 1e6, ".3f", "MW/m2")
    rep.kv("largest, and its time", f"{q[j] / 1e6:.3f} MW/m2 at "
           f"{rn.t[j]:.4f} s")
    rep.kv("power at that time", rn.P[j] / 1e6, ".4g", "MW")
    rep.kv("steady state at 10 MW", th.hA * (T0f - T0c) / A / 1e3, ".1f",
           "kW/m2")
    m135 = s[(1.35, "none")]
    rep.kv("1.35 $ without shutdown: peak", m135["Pp"] / 1e6, ".4g", "MW")
    rep.save("companion/ch13/expected/we6_fast.txt")
    rs, rn = out[(1.50, "scram")], out[(1.50, "none")]
    tt = np.linspace(0.45, 0.85, 201)
    write_csv("diagrams/data/ch13-ria.csv", ["t", "ps", "pn"],
              [[t, rs.at("P", t) / 1e6, rn.at("P", t) / 1e6] for t in tt])


if __name__ == "__main__":
    main()
