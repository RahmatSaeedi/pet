"""Lesson h1: the puff and the plume are one object.  A release of Qtot Bq
lasting a short time is a puff; the time integral of the puff concentration
at a fixed point is Qtot chi/Q.  Quadrature in time, three resolutions, with
sigma_x taken equal to sigma_y (a teaching assumption)."""
import math

import numpy as np

import chain as ch
import common as c
from common import Report, m

cls, x, H, u = "D", 1000.0, 30.0, 5.0
sy, sz = (float(v) for v in ch.sigmas(cls, x))
sx = sy
Q = 1.0
r = Report()
r.line("Puff of 1 Bq released at the stack, observed at x = 1 km, class D")
r.kv("transit time x/u", x / u, ".1f", "s")
r.kv("puff length sigma_x / u (duration of passage)", sx / u, ".2f", "s")
r.kv("sigma_y, sigma_z at 1 km", f"{sy:.2f}, {sz:.2f}", "", "m")
tpk = x / u
cmax = float(m.puff(Q, u, tpk, x, 0.0, 0.0, H, sx, sy, sz))
r.kv("peak concentration at the ground", cmax, ".5e", "Bq/m3")
r.line()
rows = []
exact = m.puff_time_integrated_ground(Q, u, 0.0, H, sy, sz)
for n in (100, 400, 1600, 6400):
    ts = np.linspace(tpk - 8 * sx / u, tpk + 8 * sx / u, n)
    cs = np.array([float(m.puff(Q, u, t, x, 0.0, 0.0, H, sx, sy, sz)) for t in ts])
    integ = float(np.trapezoid(cs, ts))
    rows.append([n, integ, integ / exact - 1.0])
r.table(["time nodes", "integral Bq s/m3", "rel error"], rows, ["d", ".8e", ".2e"])
r.kv("closed form Q/(pi u sy sz) exp(-H2/2sz2)", exact, ".8e", "Bq s/m3")
r.line("the closed form is the plume chi/Q of a unit release")
r.line()
r.line("peak concentration of the puff over the time-mean of a plume of the")
r.line("same total released over T seconds (plume rate Q/T)")
rows = []
for T in (10.0, 60.0, 600.0, 3600.0):
    cplume = (Q / T) * float(m.chi_q_ground(u, H, sy, sz))
    rows.append([T, cmax, cplume, cmax / cplume])
r.table(["T s", "puff peak", "plume (Q/T)", "ratio"], rows, ["g", ".3e", ".3e", ".3g"])
c.save(r, "l_h1_puff")
