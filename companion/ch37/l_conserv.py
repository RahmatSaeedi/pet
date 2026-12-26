"""Lesson l_conserv: 'conservative' belongs to a named output. One input is
moved alone, every run is followed until the shutdown has acted, and two
outputs are read from the same run.

1. The film coefficient between plate and water (hot channel and core): low
   is adverse for the clad temperature and favourable for the wall flux.
2. The start power: the same direction for both outputs of an insertion, and
   the trap of a run that is stopped before the event is over.
3. The trip delay: one direction in the range where the model holds."""
import numpy as np

import common as c
import scen as s
from homayoun.report import Report, write_csv
from l_hot import CHF, CHF_SK, ria_case, ria_full_case

r = Report()
r.line("Film coefficient moved alone: 1.35 $ in 0.5 s, benchmark shutdown")
rows, csv = [], []
for x in (0.8, 1.0, 1.2):
    res, h = ria_full_case(1.35, film_x=x, core_x=x)
    rows.append([x, res.P.max() / 1e6, h["clad"], h["Tsat"], h["flux"] / 1e6,
                 CHF / h["flux"], CHF_SK / h["flux"]])
    csv.append([x, h["clad"], h["flux"] / 1e6])
r.table(["film x", "peak MW", "hot clad C", "Tsat C", "flux MW/m2",
         "Mir/flux", "S-K/flux"], rows,
        [".1f", ".1f", ".1f", ".1f", ".3f", ".2f", ".2f"])
r.line("(the factor acts on the hot channel and on the core model; the")
r.line(" boiling law of the hot channel is not scaled)")
rows = []
for x in (0.8, 1.0, 1.2):
    res, h = ria_full_case(1.35, film_x=x, core_x=x, boiling=False)
    rows.append([x, h["clad"], h["flux"] / 1e6])
r.table(["no boiling: x", "hot clad C", "flux MW/m2"], rows,
        [".1f", ".1f", ".3f"])
write_csv("diagrams/data/ch37-conserv.csv", ["x", "clad", "flux"], csv)
r.line()
r.line("Start power moved alone, runs followed until the shutdown has acted")
rows = []
for rd in (0.5, 1.5):
    for P0, lab in ((None, "1 W"), (c.P_NOM, "10 MW")):
        res, h = ria_full_case(rd, P0=P0)
        rows.append([rd, lab, res.t_trip, res.P.max() / 1e6, h["clad"],
                     h["flux"] / 1e6, res.t[-1]])
r.table(["ramp $", "start", "trip s", "peak MW", "hot clad C", "flux MW/m2",
         "run ends s"], rows, [".1f", "", ".4g", ".4g", ".1f", ".2f", ".1f"])
cut = s.ria(0.5, 0.5, 2.0)
r.kv("0.5 $ from 1 W stopped at 2 s: power then", cut.P[-1], ".2f", "W")
H = c.load(37, "hot").HotChannel()
r.kv("  hot clad then (power of a few watts)", H.Tin, ".1f", "C")
r.line("(stopped at 2 s the order of the two starts looks reversed; the")
r.line(" power is still rising, so the value belongs to the stop, not to")
r.line(" the event)")
r.line()
r.line("1.50 $ in 0.5 s with shutdown: the trip delay, for comparison")
rows = []
for dl in (0.0125, 0.025, 0.05):
    res, x = ria_case(delay=dl, boiling=True)
    assert s.finished(res)
    rows.append([dl * 1e3, res.P.max() / 1e6, x["clad"], x["centre"],
                 x["flux"] / 1e6, x["flux"] / CHF, x["flux"] / CHF_SK])
r.table(["delay ms", "peak MW", "hot clad C", "centre C", "flux MW/m2",
         "flux/Mir", "flux/S-K"], rows,
        [".1f", ".1f", ".1f", ".1f", ".2f", ".2f", ".2f"])
r.save(c.out("l_conserv"))
