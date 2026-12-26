"""Lesson f-cons: primary consolidation settlement of the clay under the raft."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
F = c.R("footing")
Lx, Ly, Dr = F["raft_x_m"], F["raft_y_m"], F["raft_depth_m"]
zw = L["z_water_m"]
qnet = F["raft_gross_kPa"] - m.stress_profile(L, Dr, zw)[0]
Cc, e0 = L["Cc_clay"], L["e"][2]
z0, z1 = L["top_m"][2], L["bottom_m"][2]
H = z1 - z0
r = Report()
r.line(f"clay {z0:.0f}-{z1:.0f} m, Cc = {Cc:.2f}, e0 = {e0:.2f}, net pressure {qnet:.3f} kPa")
r.kv("Cc / (1 + e0)", Cc / (1 + e0), ".5f")
# one layer, centre values
zc = 0.5 * (z0 + z1)
s0 = m.stress_profile(L, zc, zw)[2]
ds = m.rect_center(qnet, Lx, Ly, zc - Dr)
Sc1 = m.consolidation_settlement(Cc, e0, H, s0, ds)
r.kv("mid-depth sigma_v0'", s0, ".3f", "kPa")
r.kv("mid-depth delta sigma (z' = 8 m below the base)", ds, ".3f", "kPa")
r.kv("delta sigma / net", ds / qnet, ".4f")
r.kv("log10((s0 + ds)/s0)", math.log10((s0 + ds) / s0), ".5f")
r.kv("one-layer settlement", Sc1, ".5f", "m")
r.line()
r.line("sublayers: n equal slices, each at its own mid-depth")
r.line("   n   settlement mm   change from the previous")
sc = {}
prev = None
for n in (1, 2, 3, 6, 12, 24):
    tot = 0.0
    h = H / n
    for k in range(n):
        z = z0 + (k + 0.5) * h
        s_ = m.stress_profile(L, z, zw)[2]
        d_ = m.rect_center(qnet, Lx, Ly, z - Dr)
        tot += m.consolidation_settlement(Cc, e0, h, s_, d_)
    sc[n] = tot
    r.line(f"  {n:2d}   {1000 * tot:11.3f}      " + ("" if prev is None else f"{1000 * (tot - prev):+9.3f}"))
    prev = tot
rich = sc[24] - (sc[12] - sc[24]) / 3.0
r.kv("Richardson estimate (order 2) from n = 12, 24", 1000 * rich, ".3f", "mm")
r.line()
# sensitivity to load and to Cc
for lab, qq, cc in (("net x 0.8", 0.8 * qnet, Cc), ("net x 1.2", 1.2 * qnet, Cc), ("Cc x 0.8", qnet, 0.8 * Cc), ("Cc x 1.2", qnet, 1.2 * Cc)):
    tot = 0.0
    h = H / 12
    for k in range(12):
        z = z0 + (k + 0.5) * h
        tot += m.consolidation_settlement(cc, e0, h, m.stress_profile(L, z, zw)[2], m.rect_center(qq, Lx, Ly, z - Dr))
    r.line(f"  {lab:<10} n = 12: {1000 * tot:9.3f} mm  ({tot / sc[12]:.4f} of base)")
# stress profile used (n = 12)
r.line()
r.line("  z m    sigma_v0'    delta sigma   ratio")
for z in (8.5, 9.5, 10.5, 11.5, 12.5, 13.5):
    s_ = m.stress_profile(L, z, zw)[2]
    d_ = m.rect_center(qnet, Lx, Ly, z - Dr)
    r.line(f"  {z:5.1f}  {s_:9.3f}   {d_:10.3f}   {d_ / s_:6.3f}")
r.save(c.out("l_f_cons"))
c.publish(Sc_one=Sc1, Sc_n12=sc[12], Sc_n24=sc[24], Sc_n1=sc[1], Sc_n2=sc[2], Sc_n3=sc[3], Sc_n6=sc[6], Sc_rich=rich, ds_mid=ds, s0_mid=s0,
          cc_over_1e=Cc / (1 + e0))
