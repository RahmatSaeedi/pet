"""WE 47-1: Terzaghi-type bearing capacity of an eccentrically loaded strip."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
F = c.R("footing")
B, D, Q, e, FS = F["we1_B_m"], F["we1_depth_m"], F["we1_Q_kN_per_m"], F["we1_ecc_m"], F["FS"]
zw = L["z_water_m"]
phi = 30.0
g_m, g_s = m.layer_gamma(L, 0, False), m.layer_gamma(L, 0, True)
Nq = m.nq_prandtl(phi)
Ng = m.ub_factor(phi, 8, "gamma", True, restarts=2)[0]
r = Report()


# [start: solve]
def qult(Beff):
    q = g_m * D                         # surcharge: soil beside the base
    gam = m.gamma_eff_water(g_m, g_s, zw - D, Beff)  # weight term, water
    return q, gam, q * Nq + 0.5 * gam * Beff * Ng


Be = m.meyerhof_width(B, e)
q, gam, qu_c = qult(B)
_, gam_e, qu_e = qult(Be)
p_c, p_e = Q / B, Q / Be
# [end: solve]
r.kv("surcharge q = gamma D", q, ".3f", "kPa")
r.kv("Nq (exact), N_gamma (upper bound, n = 8)", Nq, ".4f").lines[-1] += f" , {Ng:.4f}"
r.kv("water table below the base", zw - D, ".2f", "m")
r.kv("concentric: gamma_eff for B = 2.5", gam, ".4f", "kN/m3")
r.kv("concentric: qult", qu_c, ".3f", "kPa")
r.kv("concentric: pressure Q/B", p_c, ".3f", "kPa")
r.kv("concentric: factor of safety", qu_c / p_c, ".4f")
r.kv("eccentric: B' = B - 2e", Be, ".3f", "m")
r.kv("eccentric: gamma_eff for B'", gam_e, ".4f", "kN/m3")
r.kv("eccentric: qult(B')", qu_e, ".3f", "kPa")
r.kv("eccentric: pressure Q/B'", p_e, ".3f", "kPa")
r.kv("eccentric: factor of safety", qu_e / p_e, ".4f")
r.kv("allowable load per m with FS = 3 (eccentric)", qu_e * Be / FS, ".3f", "kN/m")
NgX = c.R("field_test")["Ng30_exact"]
qx = q * Nq + 0.5 * gam_e * Be * NgX
r.kv("eccentric with N_gamma = 14.75 (no surcharge): qult", qx, ".3f", "kPa")
r.kv("eccentric with N_gamma = 14.75: factor of safety", qx / p_e, ".4f")
FT = c.R("field_test")
lam = {}
for nm, BB, gg, pp in (("concentric", B, gam, p_c), ("eccentric", Be, gam_e, p_e)):
    ln = q / (gg * BB)
    NL = m.ngamma_surcharge(30.0, ln, FT["Ng30_exact"], FT["Ng30_max"])
    ql = q * Nq + 0.5 * gg * BB * NL
    lam[nm] = (NL, ql, ql / pp)
    r.line(f"{nm}: lambda {ln:.3f}, N_gamma {NL:.2f}, qult {ql:.1f} kPa, ratio {ql / pp:.3f}")
r.kv("contact pressure max, min (linear)", m.contact_pressure(Q, B, e)[0], ".3f", "kPa").lines[-1] += f" , {m.contact_pressure(Q, B, e)[1]:.3f}"
r.kv("B/6", B / 6, ".4f", "m")
# sensitivity: phi 28 / 32 via N from n = 4
sens = {}
for p in (28.0, 32.0):
    ng = m.ub_factor(p, 4, "gamma", True, restarts=2)[0]
    ge = m.gamma_eff_water(g_m, g_s, zw - D, Be)
    sens[p] = g_m * D * m.nq_prandtl(p) + 0.5 * ge * Be * ng
    r.kv(f"eccentric qult with phi = {p:.0f} (N_gamma n = 4)", sens[p], ".3f", "kPa")
# pseudo-static origin of the eccentricity: horizontal inertia force k_h Q at height h
PS = c.R("pseudo_static")
pga = c.hv(42, "seismic.pga_475_a")          # in g
kh = PS["kh_fraction_of_pga"] * pga
hp = PS["pier_height_m"]
e_ps = kh * hp                               # M / Q = (k_h Q h) / Q
Be_ps = m.meyerhof_width(B, e_ps)
_, _, qu_ps = qult(Be_ps)
r.line()
r.kv("PGA(475 a) read from Chapter 42", pga, ".4f", "g")
r.kv("k_h = fraction x PGA", kh, ".5f")
r.kv("pseudo-static eccentricity e = k_h h", e_ps, ".4f", "m")
r.kv("B' = B - 2e (pseudo-static e)", Be_ps, ".4f", "m")
r.kv("qult(B') with the pseudo-static e", qu_ps, ".3f", "kPa")
r.kv("factor of safety with the pseudo-static e", qu_ps / (Q / Be_ps), ".4f")
r.save(c.out("we1"))
c.publish(we1_q=q, we1_gam=gam, we1_qu_c=qu_c, we1_pc=p_c, we1_FS_c=qu_c / p_c, we1_Be=Be, we1_gam_e=gam_e, we1_qu_e=qu_e, we1_pe=p_e, we1_FS_e=qu_e / p_e,
          we1_allow=qu_e * Be / FS, we1_phi28=sens[28.0], we1_phi32=sens[32.0], we1_Ng=Ng, we1_qx=qx, we1_FSx=qx / p_e, we1_FSlam_c=lam["concentric"][2], we1_FSlam_e=lam["eccentric"][2], we1_qlam_e=lam["eccentric"][1],
          we1_pga475=pga, we1_kh=kh, we1_e_ps=e_ps, we1_FS_ps=qu_ps / (Q / Be_ps))
