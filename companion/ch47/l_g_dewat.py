"""Lesson g-dewat: radial flow to a well (Dupuit), the equivalent well for a pit,
and how little the answer depends on the radius of influence."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
G = c.R("groundwater")
zw = L["z_water_m"]
k = G["k_sand_m_s"]
zb = G["aquifer_base_m"]
H = zb - zw
h_final = zb - (G["pit_depth_m"] + G["drawdown_margin_m"])
re = math.sqrt(G["pit_x_m"] * G["pit_y_m"] / math.pi)
R = G["R_m"]
r = Report()
r.kv("saturated thickness before pumping H", H, ".2f", "m")
r.kv("head to keep at the pit (pit depth + 0.5 m margin)", h_final, ".2f", "m")
r.kv("drawdown s", H - h_final, ".2f", "m")
r.kv("equivalent radius sqrt(A/pi)", re, ".3f", "m")
Q = m.well_unconfined(k, H, h_final, R, re)
r.kv("Q = pi k (H^2 - h^2)/ln(R/re), R = 150 m", Q, ".5f", "m3/s")
r.kv("same", Q * 3600.0, ".3f", "m3/h")
r.line()
r.line("radius of influence R against Q (everything else fixed)")
r.line("    R m    ln(R/re)   Q m3/h    Q/Q(150)")
Qs = {}
for RR in (40.0, 75.0, 150.0, 300.0, 600.0, 1200.0):
    q = m.well_unconfined(k, H, h_final, RR, re)
    Qs[RR] = q
    r.line(f"  {RR:6.0f}   {math.log(RR / re):8.4f}   {q * 3600:8.3f}   {q / Q:8.4f}")
r.line()
r.line("head profile h(r) for R = 150 m")
r.line("   r m    h m     drawdown m")
for rr in (re, 15.0, 25.0, 50.0, 100.0, 150.0):
    hh = m.drawdown_unconfined(k, H, Q, R, rr)
    r.line(f"  {rr:6.2f}  {hh:6.3f}   {H - hh:8.3f}")
# numerical route: integrate Q = 2 pi r h k dh/dr outward from the well radius
def rk4(Q_, r0, h0, r1, n=20000):
    f = lambda rr, hh: Q_ / (2 * math.pi * rr * hh * k)
    dr = (r1 - r0) / n
    rr, hh = r0, h0
    for _ in range(n):
        k1 = f(rr, hh)
        k2 = f(rr + dr / 2, hh + dr / 2 * k1)
        k3 = f(rr + dr / 2, hh + dr / 2 * k2)
        k4 = f(rr + dr, hh + dr * k3)
        hh += dr / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        rr += dr
    return hh
h_num = rk4(Q, re, h_final, R)
r.line()
r.kv("integrating the Dupuit ODE from re to R: h(R)", h_num, ".6f", "m")
r.kv("should equal H", H, ".6f", "m")
r.kv("confined formula with D = H (comparison only)", m.well_confined(k, H, H, h_final, R, re) * 3600.0, ".3f", "m3/h")
r.kv("Q ratio R = 1200 / R = 40", Qs[1200.0] / Qs[40.0], ".4f")
r.kv("R ratio", 1200.0 / 40.0, ".1f")
r.save(c.out("l_g_dewat"))
c.publish(H_aq=H, h_final=h_final, re_pit=re, Q_dewater_m3s=Q, Q_dewater_m3h=Q * 3600.0, Q_R40=Qs[40.0], Q_R1200=Qs[1200.0], Q_R300=Qs[300.0],
          h_num_R=h_num, drawdown_s=H - h_final)
