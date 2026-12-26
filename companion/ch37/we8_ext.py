"""WE 37-8 (N): an experiment error from two initial states and a loading
error on the Chapter 21 margins. Hand route for the 10 MW start: the net
reactivity is the ramp minus feedback; the trip acts at 12 MW."""
import math

import numpy as np

import common as c
import scen as s
from homayoun.report import Report

D = c.dollar()
r = Report()
r.line("WE 37-8: 0.5 $ in 0.5 s, from 1 W and from 10 MW")
a = s.ria_full(0.5, 0.5)
b = s.ria_full(0.5, 0.5, P0=c.P_NOM)
rows = []
for lab, x in (("1 W", a), ("10 MW", b)):
    i = int(x.P.argmax())
    rows.append([lab, x.t_trip if x.t_trip else float("nan"),
                 x.P[i] / 1e6, x.E[i] / 1e6, (x.rho_ext[i] + x.rho_fb[i]) / D])
r.table(["start", "trip s", "peak MW", "E MJ", "net $ at peak"], rows,
        ["", ".4f", ".4g", ".4g", ".3f"])
r.line("(both runs are followed until the shutdown has acted)")
r.line()
# hand route from 1 W: prompt jump, then the asymptotic period
k = c.c13.kin()
i10, i80 = 10.0, 80.0
P10, P80 = a.at("P", i10), a.at("P", i80)
T = (i80 - i10) / math.log(P80 / P10)
r.kv("1 W start: power at 3 s", a.at("P", 3.0), ".2f", "W")
r.kv("1 W start: power at 10 s", P10, ".2f", "W")
r.kv("steady period between 10 and 80 s", T, ".2f", "s")
r.kv("hand: 10 s + T ln(12 MW / P(10 s))", i10 + T * math.log(12e6 / P10),
     ".1f", "s")
nf = s.ria(0.5, 0.5, 120.0, max_step=0.05, scale_f=0.0, scale_c=0.0)
r.kv("the same without feedback: trip at", nf.t_trip, ".1f", "s")
lam = np.array(k.lam)
bi = np.array(k.beta_i)
r.kv("inhour check: reactivity of that period",
     (k.Lam / T + float((bi / (1 + lam * T)).sum())) / D, ".4f", "$")
r.kv("doublings from 1 W to 12 MW", math.log2(12e6), ".1f")
r.line()
r.line("From 10 MW the trip level (12 MW) is 1.2 x the start: reached when")
r.line("the power has risen by 20 %, in a time set by the first seconds of")
r.line("the ramp; from 1 W the same ramp needs minutes, not tenths.")
r.save(c.out("we8_ext"))
