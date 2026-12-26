"""Lesson f-diff: differential settlement of a flexible loaded area, a neighbour,
and the tilt of a rigid raft under an eccentric load (Winkler)."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
F = c.R("footing")
S_ = c.R("settlement")
zw = L["z_water_m"]
Lx, Ly, Dr = F["raft_x_m"], F["raft_y_m"], F["raft_depth_m"]
qnet = F["raft_gross_kPa"] - m.stress_profile(L, Dr, zw)[0]
ax, ay, dA = S_["adjacent_x_m"], S_["adjacent_y_m"], S_["adjacent_depth_m"]
qadj = S_["adjacent_gross_kPa"] - m.stress_profile(L, dA, zw)[0]
xc = S_["centre_distance_m"]
Cc, e0 = L["Cc_clay"], L["e"][2]
z0, z1 = L["top_m"][2], L["bottom_m"][2]
NS = 6
h = (z1 - z0) / NS
raft = (-Lx / 2, Lx / 2, -Ly / 2, Ly / 2)
adj = (xc - ax / 2, xc + ax / 2, -ay / 2, ay / 2)


def settle(x, y, with_raft=True, with_adj=True):
    tot = 0.0
    for k in range(NS):
        z = z0 + (k + 0.5) * h
        s0 = m.stress_profile(L, z, zw)[2]
        d = 0.0
        if with_raft:
            d += m.rect_point(qnet, *raft, z - Dr, x, y)
        if with_adj:
            d += m.rect_point(qadj, *adj, z - dA, x, y)
        tot += m.consolidation_settlement(Cc, e0, h, s0, d)
    return tot


r = Report()
r.kv("net pressure, raft / adjacent building", qnet, ".3f", "kPa").lines[-1] += f" / {qadj:.3f}"
r.line("consolidation settlement of the clay (n = %d slices), flexible loads" % NS)
pts = {"raft centre": (0.0, 0.0), "raft edge mid (x=+10)": (10.0, 0.0), "raft far edge (x=-10)": (-10.0, 0.0),
       "raft corner": (10.0, 15.0), "adjacent centre": (xc, 0.0)}
res = {}
r.line("  point                       raft only   raft + neighbour   mm")
for nm, (x, y) in pts.items():
    a = settle(x, y, True, False)
    b = settle(x, y, True, True)
    res[nm] = (a, b)
    r.line(f"  {nm:<26} {1000 * a:9.2f}  {1000 * b:14.2f}")
sa = settle(xc, 0.0, False, True)
r.kv("adjacent building under its own load alone", 1000 * sa, ".2f", "mm")
r.line()
cen, edge = res["raft centre"][0], res["raft edge mid (x=+10)"][0]
r.kv("dishing: centre - edge mid, raft alone", 1000 * (cen - edge), ".2f", "mm")
r.kv("angular distortion over the 10 m half-width", (cen - edge) / 10.0, ".5f")
r.kv("teaching threshold", S_["limit_angular_distortion"], ".4f")
near, far = res["raft edge mid (x=+10)"][1], res["raft far edge (x=-10)"][1]
r.kv("tilt of the flexible raft toward the neighbour", (near - far) / Lx, ".5f")
r.kv("distortion raft centre -> adjacent centre", (res["adjacent centre"][1] - res["raft centre"][1]) / xc, ".5f")
# rigid raft with eccentric load, Winkler spring from the centre settlement
Q = qnet * Lx * Ly
ks = qnet / cen
e = S_["raft_ecc_m"]
w0, th = m.raft_tilt(Q, e, Lx, Ly, ks)
r.line()
r.kv("Winkler ks = qnet / S_centre", ks, ".2f", "kN/m3")
r.kv("Q = qnet L B", Q, ".1f", "kN")
r.kv("eccentricity", e, ".2f", "m")
r.kv("uniform settlement w0 = Q/(ks A)", 1000 * w0, ".2f", "mm")
r.kv("rotation theta = Q e / (ks I)", th, ".5f", "rad")
r.kv("1 / theta", 1.0 / th, ".1f")
r.kv("edge-to-edge difference theta B", 1000 * th * Lx, ".2f", "mm")
# check by moments: pressure at the two edges
pe = Q / (Lx * Ly) * (1 + 6 * e / Lx)
r.kv("edge pressure ratio 1 + 6e/B", 1 + 6 * e / Lx, ".4f")
r.save(c.out("l_f_diff"))
c.publish(S_raft_centre=cen, S_raft_edge=edge, S_raft_far=res["raft far edge (x=-10)"][0], S_adj_alone=sa, S_adj_total=res["adjacent centre"][1],
          S_raft_edge_with_adj=near, S_raft_far_with_adj=far, ang_dish=(cen - edge) / 10.0, ks_winkler=ks, theta_ecc=th, w0_winkler=w0, Q_raft=Q,
          q_adj_net=qadj, tilt_flex=(near - far) / Lx, ang_between=(res["adjacent centre"][1] - res["raft centre"][1]) / xc)
