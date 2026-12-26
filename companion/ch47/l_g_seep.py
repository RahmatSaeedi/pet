"""Lesson g-seep: Darcy flow, seepage velocity, critical gradient and the average-
gradient check for a pit with a sheet-pile wall."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
G = c.R("groundwater")
zw = L["z_water_m"]
r = Report()
ic = m.critical_gradient(L["Gs"][1], L["e"][1])
sub = m.unit_weights(L["Gs"][1], L["e"][1])["gamma_sub"]
r.line("sand: Gs = %.2f, e = %.2f" % (L["Gs"][1], L["e"][1]))
r.kv("critical gradient (Gs-1)/(1+e)", ic, ".5f")
r.kv("gamma' / gamma_w", sub / m.GW, ".5f")
r.kv("Darcy flux q = k i for i = 0.1", G["k_sand_m_s"] * 0.1, ".3e", "m/s")
r.kv("seepage velocity k i / n for i = 0.1", m.seepage_velocity(G["k_sand_m_s"], 0.1, 0.38), ".3e", "m/s")
r.line()
dh = G["pit_depth_m"] - zw
r.kv("head difference across the wall (pit base - table)", dh, ".2f", "m")
r.line("  embedment d   path L = dh + 2d   i_avg    FS = i_c / i_avg")
rows = {}
for d in (0.5, 1.0, 2.0, 3.0):
    Lp = dh + 2 * d
    ia = dh / Lp
    rows[d] = (Lp, ia, ic / ia)
    r.line(f"  {d:8.1f}      {Lp:10.2f}       {ia:6.4f}    {ic / ia:8.4f}")
r.line()
r.line("margin: the exit gradient exceeds the average by a concentration factor")
for d in (0.5, 1.0, 2.0, 3.0):
    r.line(f"  d = {d:3.1f}: boiling starts if the factor exceeds {rows[d][2]:.3f}")
# the concentration factor itself, from a two-dimensional flow net (finite differences)
# geometry: outside table at the water table, sand down to the aquifer base, wall from the
# table to d below the pit floor; every length is a multiple of the finest cell size
r.line()
r.line("flow net (2-D Laplace, five-point cells h m): exit / average gradient")
r.line("    d      h=0.25  0.125  0.0625  0.03125  limit   F_exit  F_b")
flow = {}
for d in (0.5, 1.0, 2.0, 3.0):
    v = [m.exit_gradient_ratio(d, hh, dh, zw, G["pit_depth_m"], G["aquifer_base_m"], 24.0, 8.0)
         for hh in (0.25, 0.125, 0.0625, 0.03125)]
    lim = 2.0 * v[-1] - v[-2]          # first-order Richardson: the error halves with h
    flow[d] = (v, lim)
    r.line(f"  {d:4.1f}   {v[0]:7.4f} {v[1]:6.4f} {v[2]:7.4f} {v[3]:8.4f} {lim:7.4f} {ic / (rows[d][1] * lim):7.3f} {rows[d][2]:6.3f}")
# the pit as a whole: flux through the base by Darcy, average gradient
A = G["pit_x_m"] * G["pit_y_m"]
q = G["k_sand_m_s"] * rows[2.0][1] * A
r.line()
r.kv("flux through the pit floor, d = 2 m, i_avg", q * 3600.0, ".2f", "m3/h")
r.kv("pit floor area", A, ".1f", "m2")
r.save(c.out("l_g_seep"))
c.publish(i_crit=ic, i_avg_d2=rows[2.0][1], FS_boil_d2=rows[2.0][2], FS_boil_d05=rows[0.5][2], FS_boil_d3=rows[3.0][2], q_darcy_pit_m3h=q * 3600.0,
          seep_v_i01=m.seepage_velocity(G["k_sand_m_s"], 0.1, 0.38),
          flow_C_d20_h3=flow[2.0][0][-2], flow_C_d20_h4=flow[2.0][0][-1], flow_C_d05=flow[0.5][1], flow_C_d10=flow[1.0][1], flow_C_d20=flow[2.0][1], flow_C_d30=flow[3.0][1], flow_Fexit_d2=ic / (rows[2.0][1] * flow[2.0][1]), flow_Fexit_d05=ic / (rows[0.5][1] * flow[0.5][1]))
