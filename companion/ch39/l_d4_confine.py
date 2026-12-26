"""Lesson d4: the hall as a well-mixed volume.  N' = -(lam+v) N for a puff of
activity A0 injected at t = 0; released activity = v * integral A dt.
Closed form against a fourth-order Runge-Kutta integration (same model,
exact against numerical)."""
import math

import numpy as np

import chain as ch
import common as c
from common import Report, m

net = ch.network()
conf = c.reg("source_term.confinement")
r = Report()
r.line("Fraction of the injected activity released by 2 h; total = v/(lam+v)")


def rk4(f, y0, t_end, n):
    h = t_end / n
    y = y0
    for _ in range(n):
        k1 = f(y); k2 = f(y + 0.5 * h * k1); k3 = f(y + 0.5 * h * k2); k4 = f(y + h * k3)
        y = y + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y


rows = []
T = 2 * 3600.0
for nm in ("Kr-88", "Xe-133", "I-131", "I-135"):
    lam = net.lam[net.index(nm)]
    for lab, v in (("vent", conf["vent_rate_per_h"] / 3600.0),
                   ("leak", conf["isolated_leak_per_h"] / 3600.0)):
        tot = m.box_release_integral(1.0, lam, v)
        f = lambda y: np.array([-(lam + v) * y[0], v * y[0]])
        ex = v / (lam + v) * (1.0 - math.exp(-(lam + v) * T))
        e1 = rk4(f, np.array([1.0, 0.0]), T, 20)[1] / ex - 1.0
        e2 = rk4(f, np.array([1.0, 0.0]), T, 40)[1] / ex - 1.0
        rows.append([nm, lab, tot, ex, e1, e2, e1 / e2 if e2 else float("nan")])
r.table(["nuclide", "path", "v/(lam+v)", "exact 2 h", "err n=20", "err n=40",
         "ratio"], rows, ["s", "s", ".5f", ".6f", ".2e", ".2e", ".3g"])
r.line("RK4 with 20 and 40 steps over 2 h; ratio ~16 means 4th order")
r.line()
v = conf["vent_rate_per_h"] / 3600.0
r.line("Hall residence time 1/v = %.0f s = %.2f h (vent)" % (1 / v, 1 / v / 3600))
lam = net.lam[net.index("Kr-88")]
v0 = v
r.line("Kr-88: decay removes %.3f of the removal (lam/(lam+v) vent)" % (lam / (lam + v)))
r.line()
r.line("Share that leaves the hall in the end, v/(lam+v+dep); SRS 53:")
r.line("dep 3.85e-5 1/s, inorganic iodine (Table 20); leaks 3-30 %/DAY (Table 21)")
DEP = c.reg("source_term.hall_deposition")["iodine_inorganic_per_s"]
rows = []
for lab, v in (("240 %/d", 0.1 / 3600.0), ("3 %/d", 0.03 / 86400.0)):
    rows.append([lab] + [v / (net.lam[net.index(n)] + v) for n in ("I-131", "Xe-133", "Kr-88")]
                + [v / (net.lam[net.index("I-131")] + v + DEP)])
r.table(["leak", "I-131", "Xe-133", "Kr-88", "I-131 with dep"], rows, ["s"] + [".4f"] * 4)
r.kv("deposition rate", DEP * 3600, ".4f", "1/h")
r.kv("leak/stack iodine dose ratio with deposition, from 252", 252 * rows[0][4] / rows[0][1], ".0f")
r.kv("  same, deposition on both paths", 252 * (rows[0][4] / rows[0][1]) / ((v0 / (net.lam[net.index("I-131")] + v0 + DEP)) / (v0 / (net.lam[net.index("I-131")] + v0))), ".0f")
r.line("(vented share of I-131 with deposition: %.3f)" % (v0 / (net.lam[net.index("I-131")] + v0 + DEP)))
c.save(r, "l_d4_confine")
