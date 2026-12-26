r"""Lessons i-cap, i-queue.  Raw strings only.
Run from the project root: python -X utf8 companion/ch57/l_i.py"""
import math
import common as c
import model as m
from homayoun.report import Report

CP = c.CAP
muPb = c.mu_total("lead")
RL = c.REL
A_cell = m.series_availability([m.avail(f, t) for f, t in zip(RL["mtbf_h"], RL["mttr_h"])])
prods = CP["products"]
occ = [o + t for o, t in zip(CP["occupancy_h"], CP["turnaround_h"])]

# ------------------------------------------------------------- i-cap
r = Report()
r.line("Cell count against throughput (A-1137, A-1136)")
# [start: cap]
load = [b * h for b, h in zip(CP["batches_per_week"], occ)]
cap_cell = CP["week_hours"] * A_cell * CP["util_max"]
c_shared = math.ceil(sum(load) / cap_cell)
c_dedicated = sum(math.ceil(l / cap_cell) for l in load)
# [end: cap]
r.table(["product", "batches/wk", "h per batch", "cell-h/wk"], [[p, b, h, l] for p, b, h, l in zip(prods, CP["batches_per_week"], occ, load)],
        ["s", ".1f", ".1f", ".1f"])
r.line()
r.kv("load", sum(load), ".1f", "cell-h/week")
r.kv("hours a cell offers per week", CP["week_hours"], ".0f", "h")
r.kv("availability of one cell", A_cell, ".4f")
r.kv("planning utilisation ceiling", CP["util_max"], ".2f")
r.kv("usable hours of one cell", cap_cell, ".2f", "h/week")
r.kv("load / usable hours of one cell", sum(load) / cap_cell, ".3f")
r.kv("shared cells needed", c_shared, "d")
r.kv("dedicated cells needed (one per product)", c_dedicated, "d")
r.kv("same, with availability 1 and ceiling 1", math.ceil(sum(load) / CP["week_hours"]), "d")
r.line()
d_, P_ = c.D_OP, c.P_T
rows = []
for p in prods:
    kept, _ = c.weights(p)
    T = m.required_T(P_, c.BATCH_GBQ[p] * 1000.0, c.GK(p), d_)
    x = m.thickness_for(T, kept, muPb)
    rows.append([p, c.BATCH_GBQ[p], 10 * x, m.shell_mass_kg(c.BOX["inner_W_m"], c.BOX["inner_D_m"], c.BOX["inner_H_m"], x, c.RHO["lead"])])
r.line("lead each product's own cell needs (batch activity of Chapter 32):")
r.table(["product", "GBq", "Pb mm", "shell kg"], rows, ["s", ".3f", ".1f", ".0f"])
x_max = max(q[2] for q in rows)
m_one = m.shell_mass_kg(c.BOX["inner_W_m"], c.BOX["inner_D_m"], c.BOX["inner_H_m"], x_max / 10, c.RHO["lead"])
r.kv("dedicated cells: shell mass of all four", sum(q[3] for q in rows), ".0f", "kg")
r.kv("shared cell: one shell at the worst product", m_one, ".0f", "kg")
r.kv(f"shared: {c_shared} cells at the worst product", c_shared * m_one, ".0f", "kg")
if __name__ == "__main__":
    r.save(c.out("l_cap"))

# ------------------------------------------------------------- i-queue
r = Report()
r.line("Waiting for a cell: Erlang C on the pooled batch stream (A-1138)")
# [start: queue]
n_b = sum(CP["batches_per_week"])
E_S = m.mean_service(CP["batches_per_week"], occ)
lam = n_b / CP["week_hours"]                      # batches per hour
a_off = lam * E_S                                 # offered load, in cells
rows = []
for cc in c.QUE["cells"]:
    a_eff = a_off / A_cell                        # downtime inflates the load
    if a_eff < cc:
        Cw = m.erlang_c(cc, a_eff)
        Wq = Cw / (cc / E_S - lam / A_cell)
        rows.append([cc, a_eff / cc, Cw, Wq, Wq / E_S])
    else:
        rows.append([cc, a_eff / cc, "unstable", "unstable", "unstable"])
# [end: queue]
r.kv("batches per week", n_b, ".0f")
r.kv("mean time in a cell", E_S, ".3f", "h")
r.kv("arrival rate", lam, ".4f", "per h")
r.kv("offered load a = lambda E[S]", a_off, ".4f", "cells")
r.kv("offered load / availability", a_off / A_cell, ".4f", "cells")
r.table(["cells", "rho", "P(wait)", "Wq h", "Wq / E[S]"], rows, [".0f", ".3f", ".4f", ".3f", ".3f"])
r.line()
for cv2 in (0.0, 0.25, 1.0, 2.0):
    row = [q for q in rows if q[0] == 2][0]
    r.line(f"c = 2, service cv^2 {cv2:.2f}: Wq about {(1 + cv2) / 2 * row[3]:.3f} h (Allen-Cunneen, an approximation)")
r.kv("check c = 1, rho < 1: P(wait) = rho (M/M/1 identity)", m.erlang_c(1, 0.6), ".4f")
r.kv("check c = 1, a = 0.6: Wq = rho E[S]/(1-rho)", m.mean_wait(1, 0.6, 1.0), ".4f")
if __name__ == "__main__":
    r.save(c.out("l_queue"))
