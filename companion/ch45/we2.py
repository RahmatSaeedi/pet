"""WE 45-2: two-degree-of-freedom response-spectrum analysis, by modes."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

t, a, dt = c.motion()
G = c.G
b = c.R("bldg2")
M, K = m.shear_matrices(b["m_kg"], b["k_N_m"])
# [start: solve]
w, ph = m.modes(M, K)
mass = np.diag(M)
r = Report()
z = 0.05
shp = [np.array([1.0, 1.6180339887]), np.array([1.0, -0.6180339887])]
rho = [[m.cqc_rho(0, z, z, w[i], w[j]) for j in range(2)] for i in range(2)]
sd = np.array([m.sdof_peaks(a, dt, wi, z)[0] for wi in w])
sa = w * w * sd
res = []
for i in range(2):
    L = float(shp[i] @ mass)
    Ms = float(shp[i] @ (mass * shp[i]))
    gam = L / Ms
    meff = L * L / Ms
    F = mass * shp[i] * gam * sa[i]
    res.append((L, Ms, gam, meff, F))
    r.line(f"mode {i+1}: f {w[i]/2/math.pi:.4f} Hz  L {L:.4e}"
           f"  M* {Ms:.4e}  Gamma {gam:.5f}")
    r.line(f"        m_eff {meff:.4e} kg  ({meff/mass.sum():.4f} of the mass)")
    r.line(f"        Sa {sa[i]/G:.4f} g  F1 {F[0]/1e3:.2f} kN"
           f"  F2 {F[1]/1e3:.2f} kN  V {F.sum()/1e3:.2f} kN")
V = np.array([x[4].sum() for x in res])
u2 = np.array([res[i][2] * shp[i][1] * sd[i] for i in range(2)])
drift1 = np.array([res[i][2] * shp[i][0] * sd[i] for i in range(2)])
r.line()
r.line("combined results        mode1       mode2     SRSS      CQC     ABS")
def row(nm, v, sc):
    srss_ = m.combine(v) * sc
    cqc_ = m.combine(v, rho, 'CQC') * sc
    abs_ = m.combine(v, rule='ABS') * sc
    r.line(f"{nm:<14} {v[0]*sc:10.3f} {v[1]*sc:10.3f} {srss_:9.3f}"
           f" {cqc_:8.3f} {abs_:8.3f}")
row("base shear kN", V, 1e-3)
row("top disp. mm", u2, 1000.0)
row("storey 1 mm", drift1, 1000.0)
hist = [m.sdof_history(a, dt, wi, z) for wi in w]
th_v = np.max(np.abs(sum(res[i][2] * (1e8 * shp[i][0]) * hist[i][0]
                         for i in range(2))))
th_u = np.max(np.abs(sum(res[i][2] * shp[i][1] * hist[i][0]
                         for i in range(2))))
r.kv("history: base shear", th_v / 1e3, ".2f", "kN")
r.kv("history: top displacement", th_u * 1000, ".3f", "mm")
r.kv("SRSS / history, base shear", m.combine(V) / th_v, ".4f")
r.kv("rho_12", rho[0][1], ".5f")
r.kv("sum of effective mass fractions",
     sum(x[3] for x in res) / mass.sum(), ".6f")
# [end: solve]
r.save(c.out("we2"))
c.publish(we2_f1=w[0] / 2 / math.pi, we2_f2=w[1] / 2 / math.pi, we2_V1=V[0] / 1e3, we2_V2=V[1] / 1e3, we2_Vsrss=m.combine(V) / 1e3,
          we2_Vth=th_v / 1e3, we2_gam1=res[0][2], we2_gam2=res[1][2], we2_meff1=res[0][3] / mass.sum(), we2_sa1=sa[0] / G, we2_sa2=sa[1] / G,
          we2_utop_srss=m.combine(u2) * 1000, we2_utop_th=th_u * 1000)
