"""Lesson l_cliff: the size of the insertion against the time to the trip
and the peak power, every run followed until the shutdown has acted; then
the same ramps read after three seconds (the taught mistake: the run stopped
before the event was over); then what the shutdown and the feedback each do
above one dollar."""
import numpy as np

import common as c
import scen as s
from homayoun.report import Report, write_csv

r = Report()
r.line("Ramps in 0.5 s from 1 W, benchmark shutdown, followed to the end")
rows, csv = [], []
for rd in (0.5, 0.6, 0.8, 0.9, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 1.8):
    a = s.ria_full(rd, 0.5)
    cut = s.ria(rd, 0.5, 3.0, max_step=2e-3)
    P3 = float(cut.P.max())
    i = int(a.P.argmax())
    rows.append([rd, a.t_trip, a.P[i] / 1e6, a.t[i] - a.t_trip, a.E[i] / 1e6,
                 P3 / 1e6, float(a.Tf.max())])
    csv.append([rd, a.t_trip, a.P[i] / 1e6, P3 / 1e6])
r.table(["rho $", "trip s", "peak MW", "peak-trip s", "E MJ", "max in 3 s MW",
         "mean plate C"], rows,
        [".2f", ".4g", ".4g", ".3f", ".3g", ".3g", ".1f"])
r.line("(max in 3 s = largest power if the run is stopped after three")
r.line(" seconds; below about 1 $ that is not a peak)")
R = {q[0]: q for q in rows}


def sens(a, b, k):
    return float(np.log(R[b][k] / R[a][k]) / np.log(b / a))


r.line()
rows = [[f"{a} to {b}", b / a, R[b][1] / R[a][1], sens(a, b, 1),
         R[b][2] / R[a][2], sens(a, b, 2), R[b][5] / R[a][5]]
        for a, b in ((0.5, 0.9), (0.9, 1.0), (1.0, 1.1), (1.1, 1.2), (1.2, 1.5),
                     (1.5, 1.8))]
r.table(["interval $", "input", "trip ratio", "s trip", "peak ratio",
         "s peak", "3 s ratio"], rows,
        ["", ".3f", ".3g", ".2f", ".4g", ".2f", ".4g"])
r.line("(s = ln(output ratio)/ln(input ratio), relative sensitivity)")
r.line()
r.line("What limits the peak above one dollar")
rows = []
for rd in (1.35, 1.5, 1.8):
    a = s.ria_full(rd, 0.5)
    b = s.ria(rd, 0.5, 120.0, trip=False, max_step=0.05)
    n = s.ria_full(rd, 0.5, scale_f=0.0, scale_c=0.0)
    assert b.P[-1] < 0.6 * b.P.max()           # a peak, not the end of a run
    rows.append([rd, a.P.max() / 1e6, b.P.max() / 1e6, n.P.max() / 1e6,
                 b.P[-1] / 1e6])
r.table(["rho $", "both MW", "feedback only MW", "shutdown only MW",
         "fb only, 120 s MW"], rows, [".2f", ".4g", ".4g", ".4g", ".3g"])
r.line("(feedback only: no rods; shutdown only: both feedback coefficients")
r.line(" set to zero. Below about 1.3 $ a run without rods has no peak that")
r.line(" stands out: the power creeps up to the level the feedback holds)")
r.save(c.out("l_cliff"))
write_csv("diagrams/data/ch37-cliff.csv", ["rho", "trip", "peak", "cut3"], csv)
