r"""Numbers of the five worked examples of Chapter 57 (chapters/57/_57-m-examples.qmd).
Raw strings only.  Run from the project root: python -X utf8 companion/ch57/we.py"""
import math

import common as c
import model as m
from homayoun.report import Report

mu, gl = c.mu_total("lead"), c.mu_total("lead_glass")
A0 = 1206.0                                             # rho cp of air, J/(m3 K)

r = Report()
r.line("WE 57-1: Lu-177 wall, two lines and a correction")
kept, _ = c.weights("Lu-177")
T = m.required_T(c.P_T, c.BATCH_GBQ["Lu-177"] * 1000, c.GK("Lu-177"), c.D_OP)
w1, w2 = (next(w for E, w in kept if abs(E - e) < 0.002) for e in (0.208, 0.321))
u1, u2 = (next(mu(E) for E, w in kept if abs(E - e) < 0.002) for e in (0.208, 0.321))
r.kv("required transmission", T, ".4f")
r.kv("w, mu of 208 keV", f"{w1:.3f}, {u1:.2f}")
r.kv("w, mu of 321 keV", f"{w2:.3f}, {u2:.2f}")
x = math.log(w1 / T) / u1
r.kv("first guess", x, ".4f", "cm")
for i in range(3):
    s = w2 * math.exp(-u2 * x)
    x = math.log(w1 / (T - s)) / u1
    r.line(f"  321 keV passes {s:.4f}; corrected x = {x:.4f} cm")
r.kv("all kept lines", 10 * m.thickness_for(T, kept, mu), ".2f", "mm")
r.save(c.out("we1"))

r = Report()
r.line("WE 57-2: glass for the F-18 wall")
k18, _ = c.weights("F-18")
xl = m.thickness_for(m.required_T(c.P_T, c.BATCH_GBQ["F-18"] * 1000, c.GK("F-18"), c.D_OP), k18, mu)
t = xl * mu(0.511) / gl(0.511)
r.kv("mu lead, glass at 511 keV", f"{mu(0.511):.3f}, {gl(0.511):.3f}", "", "1/cm")
r.kv("lead, glass", f"{10 * xl:.1f}, {10 * t:.1f}", "", "mm")
r.kv("mass glass, lead (0.5 x 0.4 m)", f"{0.2 * t * 10 * c.RHO['lead_glass']:.1f}, {0.2 * xl * 10 * c.RHO['lead']:.1f}", "", "kg")
r.kv("half angle, with and without thickness", f"{m.window_view_half_angle_deg(0.5, t / 100, 0.5):.1f}, {m.window_view_half_angle_deg(0.5, 0, 0.5):.1f}", "", "deg")
r.save(c.out("we2"))

r = Report()
r.line("WE 57-3: exhaust and leak of a 2 m3 cell")
r.kv("confinement", 2.0 * c.ACH_CELL_H, ".0f", "m3/h")
Q = 500 / (A0 * 5) * 3600
r.kv("cooling", Q, ".0f", "m3/h")
r.kv("rise at the confinement flow", 5 * Q / 120, ".1f", "K")
p = 0.30 * 2 ** c.N_LEAK
r.kv("leak at 100 Pa", f"{p:.2f} %/h, {p / 100 * 2000:.1f} L/h")
r.save(c.out("we3"))

r = Report()
r.line("WE 57-4: more F-18 batches")
CP, RL = c.CAP, c.REL
Ac = m.series_availability([m.avail(f, q) for f, q in zip(RL["mtbf_h"], RL["mttr_h"])])
U = CP["week_hours"] * Ac * CP["util_max"]
h18 = CP["occupancy_h"][0] + CP["turnaround_h"][0]
rest = sum(b * (o + q) for b, o, q in list(zip(CP["batches_per_week"], CP["occupancy_h"], CP["turnaround_h"]))[1:])
r.kv("usable hours of a cell; rest of the load", f"{U:.1f}, {rest:.1f}")
r.kv("nine batches", f"{9 * h18 + rest:.1f} -> {(9 * h18 + rest) / U:.2f}")
r.kv("batches that fill two cells", (2 * U - rest) / h18, ".1f")
r.save(c.out("we4"))

r = Report()
r.line("WE 57-5: better arm or smaller source (wait in programme hours, 40 of 168)")
w = m.wait_time_h(m.kerma_rate(c.ACC["residual_GBq"] * 1000, c.GK("I-131"), c.ACC["distance_m"]), c.ACC["entry_target_uGy_h"], c.T12("I-131")) * CP["week_hours"] / 168.0


def cell(M, wait):
    a = [f / (f + q + s * wait) for f, q, s in zip(M, RL["mttr_h"], RL["needs_entry"])]
    return a, math.prod(a)


for lab, M, wt in (("as it is", RL["mtbf_h"], w), ("arm twice as good", [2 * RL["mtbf_h"][0], *RL["mtbf_h"][1:]], w), ("1/32 of the source", RL["mtbf_h"], w - 5 * c.T12("I-131") / 3600 * CP["week_hours"] / 168.0)):
    a, A = cell(M, wt)
    r.line(f"{lab}: wait {wt:.0f} h; " + ", ".join(f"{q:.4f}" for q in a) + f"; cell {A:.3f}")
r.save(c.out("we5"))
