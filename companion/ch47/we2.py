"""WE 47-2: consolidation settlement and its time course for a 40 x 40 m loaded area."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
S = c.R("settlement")
zw = L["z_water_m"]
Lx, Ly, q, nsub, tyr = S["we2_x_m"], S["we2_y_m"], S["we2_net_kPa"], S["we2_sub_n"], S["we2_t_yr"]
Cc, e0 = L["Cc_clay"], L["e"][2]
z0, z1 = L["top_m"][2], L["bottom_m"][2]
H = z1 - z0
r = Report()
# hand route: one layer at mid depth, equivalent circle
zc = 0.5 * (z0 + z1)
a_eq = math.sqrt(Lx * Ly / math.pi)
s0 = m.stress_profile(L, zc, zw)[2]
ds_c = m.circle_center(q, a_eq, zc)
Sc_hand = m.consolidation_settlement(Cc, e0, H, s0, ds_c)


# [start: solve]
def settlement(n, use_rect=True):
    tot = 0.0
    h = H / n
    for k in range(n):
        z = z0 + (k + 0.5) * h
        s_ = m.stress_profile(L, z, zw)[2]
        d_ = (m.rect_center(q, Lx, Ly, z) if use_rect
              else m.circle_center(q, a_eq, z))
        tot += m.consolidation_settlement(Cc, e0, h, s_, d_)
    return tot


Sc_rect = settlement(nsub, True)
Sc_circ = settlement(nsub, False)
# [end: solve]
r.kv("equivalent circle radius", a_eq, ".4f", "m")
r.kv("mid-depth sigma_v0' (z = 11 m)", s0, ".3f", "kPa")
r.kv("mid-depth stress, equivalent circle", ds_c, ".3f", "kPa")
r.kv("mid-depth stress, exact rectangle", m.rect_center(q, Lx, Ly, zc), ".3f", "kPa")
r.kv("one layer, equivalent circle (hand route)", 1000 * Sc_hand, ".3f", "mm")
r.kv(f"{nsub} slices, exact rectangle", 1000 * Sc_rect, ".3f", "mm")
r.kv(f"{nsub} slices, equivalent circle", 1000 * Sc_circ, ".3f", "mm")
Hdr = H / 2.0
cv = S["cv_m2_per_yr"]
Tv = cv * tyr / (Hdr * Hdr)
U = m.u_avg_series(Tv)
r.kv("time factor at the chosen time", Tv, ".4f")
r.kv("degree of consolidation", U, ".5f")
r.kv("settlement at %.1f yr" % tyr, 1000 * U * Sc_rect, ".3f", "mm")
r.kv("remaining", 1000 * (1 - U) * Sc_rect, ".3f", "mm")
r.kv("t90", m.tv_for_u(0.9) * Hdr * Hdr / cv, ".4f", "yr")
r.kv("t90 if the lower boundary were sealed", m.tv_for_u(0.9) * H * H / cv, ".3f", "yr")
r.kv("Cc 20 % lower: settlement", 1000 * 0.8 * Sc_rect, ".3f", "mm")
r.save(c.out("we2"))
c.publish(we2_a=a_eq, we2_s0=s0, we2_ds_c=ds_c, we2_ds_r=m.rect_center(q, Lx, Ly, zc), we2_hand=Sc_hand, we2_rect=Sc_rect, we2_circ=Sc_circ, we2_Tv=Tv, we2_U=U,
          we2_St=U * Sc_rect, we2_t90=m.tv_for_u(0.9) * Hdr * Hdr / cv)
