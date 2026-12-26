"""Lessons on loss of flow: l_lof_bench (the two benchmark flow decays against
ANL), l_lof_tau (peak against the decay time of the flow), l_lof_after (the
second peak, flow reversal, like-for-like), l_lof_noscram (the same flow
decay without shutdown). Chapter 22's teaching model (D-914b): an equal-share
551-channel core (U-210), valve logic not modelled (U-216), no boiling,
plena or real hot channel (U-217). Comparisons are like-for-like in initial
power: the benchmark starts at 12 MW, Chapter 22's flywheel case at 10 MW."""
from __future__ import annotations

import math

import numpy as np

import common as c
import scen as s
from homayoun import data
from homayoun.report import Report, write_csv

anl = {1.0: data.reg("hrr_safety13.anl_lof_fast_leu"),
       25.0: data.reg("hrr_safety13.anl_lof_slow_leu")}


def main():
    # ------------------------------------------------------ benchmark
    r = Report()
    r.line("Benchmark loss of flow (12 MW start, trip at 85 % flow) vs ANL")
    rows, csv = [], []
    runs = {}
    for tau in (1.0, 25.0):
        x = s.lof(tau=tau)
        runs[tau] = x
        a = anl[tau]
        rows.append([f"{tau:.0f} s", x["trip"], a["trip_s"] - 1.0, x["hc1"],
                     a["fuel_C"], x["Tout1"], x["Tout1_hot"], a["outlet_C"]])
    r.line("(ANL times include 1 s of steady operation before the flow decay,")
    r.line(" so the table prints the ANL trip time minus 1.0 s)")
    r.table(["tau", "trip s", "ANL-1", "hot fuel C", "ANL", "avg out C",
             "hot out C", "ANL"],
            rows, ["", ".3f", ".2f", ".1f", ".1f", ".1f", ".1f", ".1f"])
    r.line("(model: first peak up to 15 % flow; hot fuel = Ch 13 hot-spot")
    r.line(" estimate on the two-node temperatures; ANL = PARET hot channel.")
    r.line(" avg out = core-average outlet 2 Tc - Tin, NOT comparable with")
    r.line(" ANL; hot out = Tin + 1.68 (avg out - Tin), the coolant hot-channel")
    r.line(" factor 1.4 x 1.2 of the same estimate, the like-for-like column)")
    r.line()
    r.line("Flow and power when the rods start (0.2 s after the trip)")
    rows = []
    for tau in (1.0, 25.0):
        x = runs[tau]
        W = x["W"] / x["M"].W0
        at = lambda q, y: float(np.interp(q, x["t"], y))      # noqa: E731,B023
        ts = x["trip"] + x["M"].scram_delay
        rows.append([f"{tau:.0f} s", at(x["trip"], W), at(ts, W),
                     math.exp(-ts / tau)])
    r.table(["tau", "core flow at trip", "at rod start",
             "ANL definition, at rod start"], rows, ["", ".3f", ".3f", ".3f"])
    r.line("(the trip level of 85 % is a level of the PUMP flow; ANL lets the")
    r.line(" core flow itself follow the exponential)")
    r.save(c.out("l_lof_bench"))
    x = runs[25.0]
    sel = np.linspace(0, len(x["t"]) - 1, 400).astype(int)
    write_csv("diagrams/data/ch37-lof.csv", ["t", "flow_frac", "P_rel", "Tf",
                                             "hot"],
              [[x["t"][i], x["W"][i] / x["M"].W0, x["n"][i], x["Tf"][i],
                x["hc"][i]] for i in sel])

    # ------------------------------------------------------ tau sweep
    from l_hot import lof_case
    r = Report()
    r.line("Peaks against the decay time of the flow, 12 MW start, shutdown")
    rows = []
    for tau in (0.5, 1.0, 3.0, 10.0, 25.0, 60.0):
        x, h = lof_case(tau)
        rows.append([tau, x["trip"], x["t15"], h["clad"], x["Tf1"],
                     x["rev"], x["Tf2"], x["t2"], x["Tf2"] - x["Tf1"]])
    r.table(["tau s", "trip s", "15 % s", "hot clad C", "mean 1st C", "W=0 s",
             "mean 2nd C", "at s", "2-1 K"], rows,
            [".1f", ".2f", ".2f", ".1f", ".2f", ".1f", ".2f", ".1f", ".2f"])
    r.line("(hot clad = explicit hot channel, up to 15 % flow; mean = mean")
    r.line(" plate temperature of the core model, first and second maximum;")
    r.line(" W=0 = the core flow passes zero. No hot channel is computed near")
    r.line(" zero flow: the hottest plate of the second peak is not known)")
    r.save(c.out("l_lof_tau"))
    write_csv("diagrams/data/ch37-tau.csv",
              ["tau", "hot1", "mean1", "mean2", "rev"],
              [[q[0], q[3], q[4], q[6], q[5]] for q in rows])

    # ------------------------------------------------------ after
    r = Report()
    r.line("After the shutdown: flow reversal and second peak of the mean")
    rows, more = [], []
    for lab, kw in (("exp 25s 12MW", dict(tau=25.0)),
                    ("fly 12MW", dict(flywheel=True, P=12.0e6)),
                    ("fly 10MW", dict(flywheel=True, P=10.0e6))):
        x = s.lof(t_end=3600.0, n2=8000, max_step=2.0, **kw)
        rows.append([lab, x["Tf0"], x["Tf1"], x["rev"], x["Tf2"], x["t2"],
                     x["Tf2"] - x["Tf1"], x["W"][-1]])
        P1 = float(s.decay_ratio(3600.0)[0]) * x["M"].P_init
        more.append([lab, float(np.interp(x["rev"], x["t"], x["Tc"])),
                     x["hc1"], x["hc2"], P1 / 1e3,
                     P1 / (abs(x["W"][-1]) * c.c22.water(x["Tc"][-1], "cp"))])
    r.table(["case", "Tf(0)", "1st", "W=0 s", "2nd", "at s", "2nd-1st",
             "W 1 h"], rows,
            ["", ".2f", ".2f", ".1f", ".2f", ".0f", ".2f", ".3f"])
    r.line("(mean plate temperatures in C; W in kg/s, negative = upward)")
    r.line("Like-for-like: compare rows 2 and 1 (both 12 MW), never row 3")
    r.line("with row 1; a 10 MW start has a lower first peak by itself.")
    r.line()
    r.table(["case", "water W=0 C", "spot 1st", "spot 2nd",
             "kW 1 h", "rise 1 h K"], more,
            ["", ".1f", ".1f", ".1f", ".1f", ".1f"])
    r.line("(water W=0 = mean water when the flow passes zero; the last two")
    r.line(" columns: decay power and water rise after 1 h)")
    r.line("(spot = Ch 13 estimate with all factors at one point; near")
    r.line(" zero flow its validity is not known)")
    r.line()
    r.line("Fission still running after the shutdown (tau 25 s): share of the")
    r.line("initial power, against the decay heat")
    x = runs[25.0]
    rows = []
    for q in (10.0, 26.0, 60.0, 84.0):
        z = x["trip"] + x["M"].scram_delay + q
        rows.append([q, float(np.interp(z, x["t"], x["n"])),
                     float(s.decay_ratio(q)[0]), float(np.interp(z, x["t"], x["W"]))
                     / x["M"].W0])
    r.table(["s after rods", "fission", "decay", "core flow"], rows,
            [".0f", ".4f", ".4f", ".4f"])
    r.save(c.out("l_lof_after"))
    x = runs[25.0]
    k = np.where(x["t"] <= 200.0)[0][::12]
    write_csv("diagrams/data/ch37-after.csv", ["t", "flow", "mean"],
              [[x["t"][q], x["W"][q] / x["M"].W0, x["Tf"][q]] for q in k])

    # ------------------------------------------------------ no scram
    r = Report()
    r.line("The same flow decay with no shutdown at all (model, no boiling)")
    rows = []
    for tau in (1.0, 25.0):
        x = s.lof(tau=tau, trip=False, t_end=120.0, n2=3000)
        i = int(np.argmax(x["Tf"]))
        rows.append([f"{tau:.0f} s", x["Tf"].max(), x["t"][i],
                     float(x["n"][i]), float(x["n"][-1])])
    r.table(["tau", "mean max C", "at s", "n at max", "n 120 s"],
            rows, ["", ".1f", ".1f", ".4f", ".4f"])
    r.line("(n = fission power over its initial value, brought down by the")
    r.line(" feedback alone; the hot channel would boil long before the mean")
    r.line(" reaches these temperatures: outside the model)")
    r.save(c.out("l_lof_noscram"))


if __name__ == "__main__":
    main()
