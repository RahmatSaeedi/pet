"""Lessons on reactivity insertion: l_ria_step (steps and the prompt jump),
l_ria_ramp (benchmark ramps against ANL), l_ria_delay (trip delay and ramp
rate), l_ria_cliff (the prompt-critical cliff, with and without shutdown).
Chapter 13's two-node core on Chapter 12's kinetics matrix; no boiling in the
model (U-217), so no peak above about 100 C is a prediction."""
from __future__ import annotations

import math

import numpy as np

import common as c
import scen as s
from homayoun import data
from homayoun.report import Report, write_csv

m = c.own
D = c.dollar()
beta = c.BETA
anl = {1.5: data.reg("hrr_kin12.anl_fast_leu_150"),
       1.35: data.reg("hrr_kin12.anl_fast_leu_135")}
anl_slow = data.reg("hrr_kin12.anl_slow_leu")


def peak(r):
    i = int(r.P.argmax())
    return r.t[i], r.P[i], r.E[i]


def main():
    # ---------------------------------------------------------- step
    r = Report()
    r.line("Steps from 1 W critical: prompt jump and the benchmark trip chain")
    r.line("(nan = 12 MW never reached: the feedback holds a steady power below it)")
    rows = []
    for rd in (0.2, 0.4, 0.6, 0.8, 0.9):
        long = rd < 0.3      # held by the feedback below the trip level
        res = s.ria(rd, 0.0, 6000.0 if long else 600.0, trip=True,
                    max_step=2.0 if long else 0.2)
        assert (s.finished(res) if not long else
                abs(res.P[-1] / res.at("P", 5000.0) - 1) < 1e-3)
        tau_p = c.c13.kin().Lam / (beta - rd * D)
        sol = c.m12.solve(lambda tt, rr=rd * D: rr, c.c13.kin(), 5 * tau_p,
                          t_eval=[5 * tau_p])
        tp, Pp, Ep = peak(res)
        rows.append([rd, m.prompt_jump_ratio(rd * D, beta), float(sol.n[0]),
                     res.t_trip if res.t_trip else math.nan, Pp / 1e6,
                     Ep / 1e6])
    r.table(["step $", "beta/(beta-rho)", "n(5 tau_p)", "trip s", "peak MW",
             "E MJ"], rows, [".2f", ".4f", ".4f", ".2f", ".4g", ".4g"])
    r.line("(jump = beta/(beta-rho); n(5 tau_p) = Chapter 12 solver, no feedback,")
    r.line(" at five prompt times tau_p = Lambda/(beta-rho), delayed part included)")
    r.line()
    rows = []
    for rd in (1.05, 1.2, 1.35):
        res = s.ria(rd, 0.0, 5.0, trip=True, max_step=0.002)
        tp, Pp, Ep = peak(res)
        rows.append([rd, res.t_trip or math.nan, tp, Pp / 1e6, Ep / 1e6])
    r.table(["step $", "trip s", "t peak s", "peak MW", "E MJ"], rows,
            [".2f", ".4f", ".4f", ".4g", ".4g"])
    r.line("(steps above 1 $ are prompt critical: power grows with the")
    r.line(" prompt period, and the trip chain acts on a 25 ms delay)")
    k13 = c.c13.kin()
    tg = np.linspace(0.0, 1.0, 201)
    cols = [c.m12.solve(lambda tt, rr=rd * D: rr, k13, 1.0, t_eval=tg).n
            for rd in (0.5, 0.9, 1.1)]
    write_csv("diagrams/data/ch37-step.csv", ["t", "n050", "n090", "n110"],
              [[tg[q], *[float(co[q]) for co in cols]] for q in range(len(tg))])
    r.line()
    r.line("Power after one second over the start, no feedback, no shutdown")
    for lab, co in zip(("0.5 $", "0.9 $", "1.1 $"), cols):
        r.kv(lab, float(co[-1]), ".4g")
    r.save(c.out("l_ria_step"))

    # ---------------------------------------------------------- ramp
    r = Report()
    r.line("Benchmark ramps with the benchmark shutdown definition vs ANL")
    rows = []
    for rd, tr in ((0.09, None), (1.35, 0.5), (1.5, 0.5)):
        if tr is None:
            res = s.ria(0.09 * 30.0, 30.0, 30.0, max_step=0.01,
                        ramp_max=3.0 * D)
            a = anl_slow
            name = "0.09 $/s"
        else:
            res = s.ria(rd, tr, 1.2)
            a = anl[rd]
            name = f"{rd} $/0.5 s"
        tp, Pp, Ep = peak(res)
        rows.append([name, res.t_trip, a["trip_s"], Pp / 1e6, a["p_peak_MW"],
                     Ep / 1e6, a["e_peak_MJ"]])
    r.table(["ramp", "trip s", "ANL", "peak MW", "ANL", "E MJ", "ANL"], rows,
            ["", ".4g", ".4g", ".4g", ".4g", ".4g", ".4g"])
    r.line()
    r.line("The model power with and without feedback, 1.50 $ in 0.5 s")
    fb = s.ria(1.5, 0.5, 1.2)
    nf = s.ria(1.5, 0.5, 1.2, scale_f=0.0, scale_c=0.0)
    rows = [["with feedback", *[x / 1e6 if i else x for i, x in
                                 enumerate(peak(fb)[:2])], peak(fb)[2] / 1e6],
            ["no feedback", *[x / 1e6 if i else x for i, x in
                              enumerate(peak(nf)[:2])], peak(nf)[2] / 1e6]]
    r.table(["case", "t peak s", "peak MW", "E MJ"], rows,
            ["", ".4f", ".4g", ".4g"])
    r.line("(the shutdown acts at 12 MW + 25 ms, before feedback matters)")
    r.save(c.out("l_ria_ramp"))

    # ---------------------------------------------------------- delay
    r = Report()
    r.line("Peak power of the 1.50 $ in 0.5 s ramp against the trip delay")
    rows, csv = [], []
    base = None
    for dl in (0.0125, 0.025, 0.05, 0.10, 0.20):
        res = s.ria(1.5, 0.5, 2.0, delay=dl)
        assert s.finished(res) and res.t[-1] > res.t_trip + dl + 0.5
        tp, Pp, Ep = peak(res)
        base = Pp if dl == 0.025 else base
        rows.append([dl * 1e3, Pp / 1e6, Ep / 1e6, res.t_trip])
        csv.append([dl, Pp / 1e6])
    for row in rows:
        row.append(row[1] * 1e6 / base)
    r.table(["delay ms", "peak MW", "E MJ", "trip s", "peak/peak(25 ms)"],
            rows, [".1f", ".4g", ".4g", ".4f", ".3f"])
    r.line()
    r.line("Peak power against the insertion rate (insertion goes on until")
    r.line("the shutdown acts), shutdown definition of the benchmark")
    rows = []
    for rate in (0.09, 0.3, 1.0, 2.0, 3.0, 4.0):
        t_end = 30.0 if rate < 0.5 else 2.0
        res = s.ria(rate * 20.0, 20.0, t_end, ramp_max=3.0 * D,
                    max_step=0.002 if rate > 0.5 else 0.01)
        tp, Pp, Ep = peak(res)
        net = (res.rho_ext + res.rho_fb)[int(res.P.argmax())] / D
        hot = float(c.c13.hot_channel(res.t.size and c.c13.thermal().Tin,
                                      res.Tf, res.Tc).max())
        assert res.t[-1] > res.t_trip + 0.5
        rows.append([rate, res.t_trip, Pp / 1e6, Ep / 1e6, net, hot])
    r.table(["rate $/s", "trip s", "peak MW", "E MJ", "net $", "hot-spot C"],
            rows, [".2f", ".4f", ".4g", ".4g", ".3f", ".0f"])
    r.line("(hot-spot clad estimate of Ch 13, no boiling in the model: the")
    r.line(" values above about 120 C are not predictions, U-217)")
    r.save(c.out("l_ria_delay"))
    write_csv("diagrams/data/ch37-ria-delay.csv", ["delay_s", "peak_MW"], csv)


if __name__ == "__main__":
    main()
