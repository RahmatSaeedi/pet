"""Lesson h-store: mass balance for a storage volume: constant release against a
triangular inflow (closed form), numerical integration, and an orifice-released
tank (level-pool routing)."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

PI = c.R("pipes")
V = c.V()
Qp = V["Q_apron_10min"]
tb = PI["hydrograph_tb_min"] * 60.0
r = Report()
r.kv("peak inflow Qp (rational, apron, 10 min)", Qp * 1000, ".3f", "L/s")
r.kv("base time tb", tb / 60, ".1f", "min")
r.kv("inflow volume 0.5 Qp tb", 0.5 * Qp * tb, ".4f", "m3")
r.line()
r.line("constant release Qo: storage = 0.5 tb (Qp - Qo)^2 / Qp")
r.line("  Qo L/s   closed form m3   numeric (dt = 1 s)   fraction of inflow volume")
res = {}
for Qo in (0.0, 0.005, 0.010, 0.015, 0.020, 0.0262):
    cf = m.detention_const(Qp, tb, Qo)
    t = np.arange(0.0, tb, 1.0)
    q = np.array([m.tri_hydrograph(Qp, tb, x) for x in t])
    num = float(np.maximum(q - Qo, 0.0).sum() * 1.0) if Qo >= 0 else 0.0
    # peak storage = integral of excess over the exceedance period
    res[Qo] = (cf, num)
    r.line(f"  {Qo * 1000:6.1f}   {cf:13.4f}   {num:16.4f}   {cf / (0.5 * Qp * tb):12.4f}")
r.line()
A, Cd, d = PI["basin_area_m2"], PI["orifice_Cd"], PI["orifice_d_mm"] / 1000.0
hmax, Qomax, Vmax = m.level_pool(Qp, tb, A, Cd, d, 1.0)
hm2, Qom2, Vm2 = m.level_pool(Qp, tb, A, Cd, d, 0.25)
r.line("tank of %.0f m2 plan with a %.0f mm orifice at the floor (Cd = %.2f)" % (A, d * 1000, Cd))
r.kv("peak depth, dt = 1 s", hmax, ".5f", "m")
r.kv("peak depth, dt = 0.25 s", hm2, ".5f", "m")
r.kv("peak outflow", Qomax * 1000, ".4f", "L/s")
r.kv("peak stored volume", Vmax, ".4f", "m3")
r.kv("peak attenuation 1 - Qomax/Qp", 1 - Qomax / Qp, ".4f")
r.save(c.out("l_h_store"))
c.publish(V_in=0.5 * Qp * tb, V_det_5=res[0.005][0], V_det_10=res[0.010][0], V_det_20=res[0.020][0], V_num_10=res[0.010][1], hmax=hmax, hmax_fine=hm2,
          Qomax=Qomax, Vmax_pool=Vmax, Qp_apron=Qp)
