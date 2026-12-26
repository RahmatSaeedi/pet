"""The puzzle: the stack 10 m higher.  Inhaled dose (ground concentration) and
the cloud gamma dose, class D, same release; effective height 34 -> 44 m."""
import math

import chain as ch
import cloud
import common as c
from common import Report, m
from homayoun.report import write_csv

g = c.reg("stack.geometry")
u10, p = ch.met("D")
r = Report()
rows, out = [], []
u1, u2 = (m.power_law_wind(u10, h, p) for h in (30.0, 40.0))
H1 = ch.chi_q_at("D", 300.0, "vented")[2]
H2 = 40.0 + m.momentum_rise(g["exit_velocity_m_s"], g["stack_diameter_m"], u2, 3.0) \
    + m.briggs_rise(m.buoyancy_flux(8.0, 1.0, 300.0, 288.0), u2, 300.0)
r.kv("effective heights", f"{H1:.2f}, {H2:.2f}", "", "m")
r.kv("winds", f"{u1:.3f}, {u2:.3f}", "", "m/s")
for x in (200.0, 300.0, 400.0, 500.0, 700.0, 1000.0, 1500.0, 2000.0, 3000.0, 5000.0, 10000.0):
    sy, sz = (float(v) for v in ch.sigmas("D", x))
    e1, e2 = (math.exp(-0.5 * (H / sz) ** 2) for H in (H1, H2))
    q1, q2 = (float(m.chi_q_ground(u, H, sy, sz)) for u, H in ((u1, H1), (u2, H2)))
    k1, k2 = (cloud.kerma_per_release("D", x, "vented", 1.0, H=H, u=u) for u, H in ((u1, H1), (u2, H2)))
    rows.append([x, sy, sz, e1, e2, q1, q2, q2 / q1, k2 / k1])
    out.append([x, q1, q2, q2 / q1, k2 / k1])
r.table(["x m", "sy", "sz", "exp 1", "exp 2", "chi/Q 1", "chi/Q 2", "ratio", "cloud ratio"], rows,
        ["g", ".1f", ".2f", ".4f", ".4f", ".3e", ".3e", ".3f", ".3f"])
r.line()
r.line("hand route with H = 34 and 44 m, u ratio left out")
for x in (300.0, 2000.0, 5000.0):
    sz = float(ch.sigmas("D", x)[1])
    r.kv(f"{x:.0f} m: exp(-(44^2-34^2)/(2 sz^2))", math.exp(-(44 ** 2 - 34 ** 2) / 2 / sz ** 2), ".4f")
r.line()
r.line("the two effects apart, class D")
for x in (300.0, 2000.0, 5000.0):
    sz = float(ch.sigmas("D", x)[1])
    ex = math.exp((H1 ** 2 - H2 ** 2) / 2 / sz ** 2)
    r.kv(f"{x:.0f} m: exponent x wind", f"{ex:.3f} x {u1 / u2:.3f} = {ex * u1 / u2:.3f}")
r.line()
r.line("the same ten metres in five classes: chi/Q after / before")
F = m.buoyancy_flux(g["exit_velocity_m_s"], g["stack_diameter_m"],
                    g["exit_temperature_K"], g["ambient_temperature_K"])


def ratio(cls, x):
    u10_, p_ = ch.met(cls)
    q_ = []
    for h in (30.0, 40.0):
        u = m.power_law_wind(u10_, h, p_)
        H = h + m.momentum_rise(g["exit_velocity_m_s"], g["stack_diameter_m"], u, 3.0) + m.briggs_rise(F, u, x)
        q_.append(float(m.chi_q_ground(u, H, *ch.sigmas(cls, x))))
    return q_[1] / q_[0]


r.table(["class", "sz 2 km", "300 m", "2 km", "5 km"],
        [[k, float(ch.sigmas(k, 2000.0)[1])] + [ratio(k, x) for x in (300.0, 2000.0, 5000.0)] for k in "BCDEF"],
        ["s", ".1f", ".3g", ".3f", ".3f"])
c.save(r, "l_a_puzzle")
write_csv("diagrams/data/ch39-puzzle.csv", ["x", "q30", "q40", "ratio", "cloud"], out, ".5g")
