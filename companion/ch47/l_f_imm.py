"""Lesson f-imm: constrained modulus, vertical-stress profile under a raft and the
immediate (elastic, drained sand) settlement by layer integration."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
F = c.R("footing")
S = c.R("settlement")
Lx, Ly, Dr = F["raft_x_m"], F["raft_y_m"], F["raft_depth_m"]
sv_base = m.stress_profile(L, Dr, L["z_water_m"])[0]
qnet = F["raft_gross_kPa"] - sv_base
M = m.constrained_modulus(S["E_sand_kPa"], S["nu_sand"])
r = Report()
r.kv("total stress at the raft base (3 m)", sv_base, ".3f", "kPa")
r.kv("net pressure = gross - sigma_v(3 m)", qnet, ".3f", "kPa")
r.kv("constrained modulus M (E 25 MPa, nu 0.3)", M, ".1f", "kPa")
r.kv("M / E", M / S["E_sand_kPa"], ".4f")
r.kv("M/E at nu = 0.49 (towards the incompressible limit)", 0.51 / (1.49 * 0.02), ".2f")
r.line()
r.line("sand under the raft base, depth 3-6 m (z' = depth below the base 0-3 m)")
r.line("  z' m   stress under centre (kPa)   share of net")
for zp in (0.25, 0.75, 1.5, 2.25, 2.75):
    d = m.rect_center(qnet, Lx, Ly, zp)
    r.line(f"  {zp:4.2f}   {d:12.4f}             {d / qnet:8.4f}")
f = lambda zp: m.rect_center(qnet, Lx, Ly, zp)
r.line()
r.line("settlement of the sand = sum of dsigma dz / M, midpoint rule with n slices")
vals = {}
for n in (1, 2, 4, 8, 16):
    v = m.immediate_1d(f, M, 0.0, 3.0, n)
    vals[n] = v
    r.line(f"  n = {n:2d}   S = {1000 * v:9.4f} mm")
r.line("  successive differences (mm): " + ", ".join(f"{1000 * (vals[a] - vals[b]):.4f}" for a, b in ((1, 2), (2, 4), (4, 8), (8, 16))))
# with the 2:1 spreading instead of exact
f21 = lambda zp: m.two_to_one(qnet, Lx, Ly, zp)
v21 = m.immediate_1d(f21, M, 0.0, 3.0, 400)
v_ex = m.immediate_1d(f, M, 0.0, 3.0, 400)
r.kv("n = 400, exact rectangle", 1000 * v_ex, ".4f", "mm")
r.kv("n = 400, 2:1 spreading", 1000 * v21, ".4f", "mm")
r.kv("ratio 2:1 / exact", v21 / v_ex, ".4f")
r.kv("hand estimate: qnet * 3 / M (no decay)", 1000 * qnet * 3.0 / M, ".4f", "mm")
# the sand reaches to the top of the clay (8 m), 5 m below the base: both parts together
v5 = m.immediate_1d(f, M, 0.0, L["top_m"][2] - Dr, 400)
r.kv("all the sand down to the clay (z' = 0-5 m)", 1000 * v5, ".4f", "mm")
r.save(c.out("l_f_imm"))
c.publish(qnet=qnet, M_sand=M, S_sand_imm=v_ex, S_sand_5m=v5, S_sand_imm_21=v21, S_imm_n1=vals[1], S_imm_n16=vals[16], sv_base3=sv_base)
