"""Lesson e-terz: the three-term bearing equation for a strip, with water table,
eccentricity, depth and a factor of safety."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
F = c.R("footing")
B, D, Qc, FS = F["B_m"], F["depth_m"], F["column_kN_per_m"], F["FS"]
zw = L["z_water_m"]
phi = 30.0
g_m = m.layer_gamma(L, 0, False)
g_s = m.layer_gamma(L, 0, True)
g_sub = g_s - m.GW
Nq = m.nq_prandtl(phi)
Ng8 = m.ub_factor(phi, 8, "gamma", True, restarts=2)[0]
Ng4 = {p: m.ub_factor(p, 4, "gamma", True, restarts=2)[0] for p in (27.0, 30.0, 33.0)}
r = Report()
r.line("strip footing B = %.1f m, D = %.1f m in the fill (phi' 30 deg, c' 0)" % (B, D))
r.kv("unit weight moist / saturated / buoyant", 0.0, ".0f").lines[-1] = f"unit weights moist, sat, buoyant .. {g_m:.3f} {g_s:.3f} {g_sub:.3f} kN/m3"
r.kv("Nq (exact)", Nq, ".4f")
r.kv("N_gamma (upper bound, n = 8)", Ng8, ".4f")
res = {}


def qult(zw_base, Beff, Ng, surcharge_sub=False):
    q = (g_sub if surcharge_sub else g_m) * D
    ge = m.gamma_eff_water(g_m, g_s, zw_base, Beff)
    return q, ge, q * Nq + 0.5 * ge * Beff * Ng


r.line()
r.line("scenario                 q kPa   gamma_eff   qult kPa   weight share")
for name, zwb, sub in (("table 1.0 m below base (design)", zw - D, False),
                       ("table at the base", 0.0, False),
                       ("table at grade (flood)", 0.0, True),
                       ("table deep (>= B below base)", 99.0, False)):
    q, ge, qu = qult(zwb, B, Ng8, sub)
    res[name] = qu
    r.line(f"{name:<30} {q:6.2f}  {ge:8.3f}  {qu:9.3f}  {0.5 * ge * B * Ng8 / qu:8.3f}")
qd = res["table 1.0 m below base (design)"]
r.line()
r.kv("applied pressure Q/B", Qc / B, ".2f", "kPa")
r.kv("allowable = qult/FS (FS = %.1f)" % FS, qd / FS, ".3f", "kPa")
r.kv("actual factor of safety qult/(Q/B)", qd / (Qc / B), ".3f")
# eccentricity
e = F["ecc_m"]
pmax, pmin = m.contact_pressure(Qc, B, e)
Be = m.meyerhof_width(B, e)
q, ge, qe = qult(zw - D, Be, Ng8)
r.line()
r.kv("eccentricity e", e, ".2f", "m")
r.kv("B/6 (kern limit)", B / 6.0, ".4f", "m")
r.kv("p_max, p_min (linear pressure)", pmax, ".2f", "kPa").lines[-1] += f" , {pmin:.2f}"
r.kv("effective width B' = B - 2e", Be, ".3f", "m")
r.kv("qult with B'", qe, ".3f", "kPa")
r.kv("pressure on B'  Q/B'", Qc / Be, ".3f", "kPa")
r.kv("factor of safety with eccentricity", qe / (Qc / Be), ".3f")
# sensitivity to phi (N_gamma n=4, Nq exact)
r.line()
r.line("sensitivity to phi (Ngamma from n = 4 bounds)")
sens = {}
for p, ng in Ng4.items():
    qq, gee, qu = qult(zw - D, B, ng)
    qq = g_m * D
    qu = qq * m.nq_prandtl(p) + 0.5 * gee * B * ng
    sens[p] = qu
    r.line(f"  phi {p:4.1f}: Nq {m.nq_prandtl(p):7.3f}  Ng {ng:7.3f}  qult {qu:8.2f} kPa")
r.kv("qult(33)/qult(27)", sens[33.0] / sens[27.0], ".4f")
r.kv("ln ratio per degree", math.log(sens[33.0] / sens[27.0]) / 6.0, ".4f", "per deg")
r.save(c.out("l_e_terz"))
qdsh = 0.5 * m.gamma_eff_water(g_m, g_s, zw - D, B) * B * Ng8 / qd
c.publish(qult_design=qd, allowable_design=qd / FS, FS_actual=qd / (Qc / B), qult_wt_base=res["table at the base"],
          qult_flood=res["table at grade (flood)"], qult_deep=res["table deep (>= B below base)"], pmax_ecc=pmax, pmin_ecc=pmin,
          Beff=Be, qult_ecc=qe, FS_ecc=qe / (Qc / Be), Ng30_n8=Ng8, gamma_eff_design=m.gamma_eff_water(g_m, g_s, zw - D, B),
          q_surch=g_m * D, qult_phi27=sens[27.0], qult_phi30=sens[30.0], qult_phi33=sens[33.0], gamma_share=qdsh,
          fill_gm=g_m, fill_gs=g_s)
