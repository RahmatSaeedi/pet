"""WE 13-5 (N): the benchmark's slow reactivity ramp with feedback.

Problem definition (IAEA-TECDOC-643, App. G-0): critical at 1 W, ramp
0.09 $/s, shutdown defined by the benchmark (negative reactivity 10 $ in
0.5 s, 25 ms after the power reaches 12 MW). These are problem-definition
parameters of a published benchmark, not settings of any reactor.
Model: six families + two-node thermal model + linear coefficients;
compared with ANL's published results (Ch 12 overlay, Table 28).
"""
from __future__ import annotations

import numpy as np

from common import (bench_scram, data, dollar, feedback, hot_channel, kin,
                    model, solver_opts, thermal)
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    k, th, fb = kin(), thermal(), feedback()
    D = dollar()
    P0 = float(data.reg("hrr_kin12.tr_initial_power"))
    rate = float(data.reg("hrr_kin12.tr_slow_ramp_leu")) * D       # 1/s
    sc = bench_scram()
    r = model.simulate(k, th, fb, P0, 14.0, rho_ext=model.ramp(rate),
                       scram=sc, **solver_opts())
    nofb = model.simulate(k, th, model.Feedback(0.0, 0.0), P0, 14.0,
                          rho_ext=model.ramp(rate), scram=sc, **solver_opts())
    return k, th, r, nofb, rate
# [end: solve]


def summary(r, th):
    tp, Pp = r.peak()
    i = int(r.P.argmax())
    hot = hot_channel(th.Tin, r.Tf, r.Tc)
    return dict(trip=r.t_trip, tp=tp, Pp=Pp, Ep=r.E[i],
                Etrip=r.at("E", r.t_trip), Tf=r.Tf.max(), Tc=r.Tc.max(),
                Tout=(2 * r.Tc - th.Tin).max(), hot=hot.max(),
                rfb=r.rho_fb[i], Tmin=model.min_period(r, r.t_trip))


def net_info(res, D):
    """Feedback and net reactivity at the trip, and the largest net
    reactivity before it (with its time), all in dollars."""
    net = (res.rho_ext + res.rho_fb) / D
    j = int(np.argmax(np.where(res.t <= res.t_trip, net, -np.inf)))
    fb_trip = res.at("rho_fb", res.t_trip) / D
    return (fb_trip, res.at("rho_ext", res.t_trip) / D + fb_trip,
            float(net[j]), float(res.t[j]))


def main():
    k, th, r, nofb, rate = solve()
    D = dollar()
    a = data.reg("hrr_kin12.anl_slow_leu")
    t = data.reg("hrr_safety13.anl_slow_leu_temps")
    s, n = summary(r, th), summary(nofb, th)
    rep = Report()
    rep.line("Slow ramp 0.09 $/s from 1 W, benchmark shutdown definition")
    rep.table(["quantity", "feedback", "no feedback", "ANL"],
              [["trip time s", s["trip"], n["trip"], a["trip_s"]],
               ["minimum period s", s["Tmin"], n["Tmin"], a["min_period_s"]],
               ["peak power MW", s["Pp"] / 1e6, n["Pp"] / 1e6, a["p_peak_MW"]],
               ["time of peak s", s["tp"], n["tp"], a["t_peak_s"]],
               ["energy at trip MJ", s["Etrip"] / 1e6, n["Etrip"] / 1e6,
                a["e_trip_MJ"]],
               ["energy at peak MJ", s["Ep"] / 1e6, n["Ep"] / 1e6,
                a["e_peak_MJ"]],
               ["feedback at peak $", s["rfb"] / D, 0.0, "-"]],
              ["", ".4g", ".4g", ".4g"])
    rep.line()
    rep.line("Net reactivity (external + feedback) before the trip, $")
    nets = [net_info(x, D) for x in (r, nofb)]
    rep.table(["quantity", "feedback", "no feedback"],
              [["feedback at trip $", nets[0][0], nets[1][0]],
               ["net at trip $", nets[0][1], nets[1][1]],
               ["largest net before trip $", nets[0][2], nets[1][2]],
               ["time of largest net s", nets[0][3], nets[1][3]]],
              ["", ".4g", ".4g"])
    rep.line()
    rep.line("Peak temperatures, C (model nodes are core averages)")
    rep.table(["quantity", "model", "ANL hot channel"],
              [["fuel node / fuel", s["Tf"], t["fuel_C"]],
               ["hot-spot clad estimate", s["hot"], t["clad_C"]],
               ["outlet (mean / hot)", s["Tout"], t["outlet_C"]]],
              ["", ".2f", ".1f"])
    rep.kv("ramp rate", rate * 1e5, ".4f", "pcm/s")
    rep.save("companion/ch13/expected/we5_slow.txt")
    write_csv("diagrams/data/ch13-slow.csv", ["t", "p", "pn"],
              [[x, r.at("P", x) / 1e6, nofb.at("P", x) / 1e6]
               for x in [9.0 + 0.02 * j for j in range(201)]])


if __name__ == "__main__":
    main()
