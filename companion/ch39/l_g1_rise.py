"""Lesson g1: plume rise.  Buoyancy flux of the vent, a transitional rise law
(coefficients are teaching inputs, A-764) and what the rise does to the
ground-level concentration at 300 m and at its maximum."""
import math

import numpy as np

import chain as ch
import common as c
from common import Report, m

g = c.reg("stack.geometry")
b = c.reg("stack.briggs")
F = m.buoyancy_flux(g["exit_velocity_m_s"], g["stack_diameter_m"],
                    g["exit_temperature_K"], g["ambient_temperature_K"])
r = Report()
r.kv("buoyancy flux F = g v d2 dT /(4 Ts)", F, ".4f", "m4/s3")
xs_star = b["xstar_coeff"] * F ** 0.625
r.kv("x* = 14 F^(5/8)", xs_star, ".2f", "m")
r.kv("final-rise distance 3.5 x*", b["xfinal_over_xstar"] * xs_star, ".1f", "m")
r.line()
rows = []
for cls in "CDE":
    u10, p = ch.met(cls)
    u = m.power_law_wind(u10, g["stack_height_m"], p)
    for x in (100.0, 300.0, 1000.0):
        db = m.briggs_rise(F, u, x, b["buoyant_coeff"], b["xstar_coeff"], b["xfinal_over_xstar"])
        dm = m.momentum_rise(g["exit_velocity_m_s"], g["stack_diameter_m"], u, b["momentum_coeff"])
        rows.append([cls, u, x, db, dm])
r.table(["class", "u m/s", "x m", "buoyant m", "momentum m"], rows,
        ["s", ".2f", ".0f", ".2f", ".2f"])
r.line()
r.line("effect on ground chi/Q at 300 m (class D), stack H = 30 m")
cq0, u, H0 = ch.chi_q_at("D", 300.0, "vented", with_rise=False)
cq1, u, H1 = ch.chi_q_at("D", 300.0, "vented", with_rise=True)
r.kv("effective height without / with rise", f"{H0:.1f} / {H1:.1f}", "", "m")
r.kv("chi/Q without rise", cq0, ".4e", "s/m3")
r.kv("chi/Q with rise", cq1, ".4e", "s/m3")
r.kv("ratio with / without", cq1 / cq0, ".4f")
r.line("the Gaussian factor exp(-H^2/2 sz^2) at 300 m is very steep: sz = %.2f m"
       % float(ch.sigmas("D", 300.0)[1]))
r.line()
r.line("second route: 'breakup' rise, 1.54 (F/(u u*^2))^(2/3) h^(1/3), neutral")
r.line("(Hanna 1982 Eq. 2.25; u* = 0.4 u10/ln(10/z0), z0 = 0.03 m assumed)")
us = 0.4 * 5.0 / math.log(10 / 0.03)
db2 = 1.54 * (F / (u * us * us)) ** (2 / 3) * 30.0 ** (1 / 3)
dm = m.momentum_rise(g["exit_velocity_m_s"], g["stack_diameter_m"], u, b["momentum_coeff"])
r.kv("friction velocity u*", us, ".3f", "m/s")
r.kv("buoyant rise, second route", db2, ".2f", "m")
q2 = float(m.chi_q_ground(u, 30.0 + db2 + dm, *ch.sigmas("D", 300.0)))
r.kv("chi/Q at 300 m, second route / first", q2 / cq1, ".3f")
c.save(r, "l_g1_rise")
