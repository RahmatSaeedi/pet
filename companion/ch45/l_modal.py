"""Lesson f-part: response-spectrum modal analysis of the three-storey building, step by step."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

t, a, dt = c.motion()
G = c.G
z = 0.05
M, K = c.bldg3()
w, ph = m.modes(M, K)
Gam, me = m.participation(M, ph)
mass = np.diag(M)
kk = c.R("bldg3")["k_N_m"]
sd = np.array([m.sdof_peaks(a, dt, wi, z)[0] for wi in w])
sa = w * w * sd
r = Report()
r.line("mode  T s    Sd mm    Sa g   Gamma   eff. mass kg")
for i in range(3):
    r.line(f"{i+1:3d} {2*math.pi/w[i]:7.4f} {sd[i]*1000:8.3f} {sa[i]/G:7.4f} {Gam[i]:8.2f} {me[i]:12.4e}")
r.line()
r.line("modal equivalent static forces F_ji = m_j phi_ji Gamma_i Sa_i (kN)")
F = np.zeros((3, 3))
for i in range(3):
    for j in range(3):
        F[j, i] = mass[j] * ph[j, i] * Gam[i] * sa[i]
r.line("floor    mode 1     mode 2     mode 3")
for j in range(3):
    r.line(f"{j+1:5d} {F[j,0]/1e3:10.2f} {F[j,1]/1e3:10.2f} {F[j,2]/1e3:10.2f}")
Vb = F.sum(axis=0)
r.line(f"base shear per mode (kN): {Vb[0]/1e3:.2f} {Vb[1]/1e3:.2f} {Vb[2]/1e3:.2f}")
r.line(f"Gamma^2 Sa (kN):          {(me*sa)[0]/1e3:.2f} {(me*sa)[1]/1e3:.2f} {(me*sa)[2]/1e3:.2f}")
rho = [[m.cqc_rho(0, z, z, w[i], w[j]) for j in range(3)] for i in range(3)]
u_top = np.array([Gam[i] * ph[2, i] * sd[i] for i in range(3)])
Vq = Vb
r.line()
r.line("combination of the three modes")
r.line("quantity            mode1      mode2      mode3     ABS    SRSS    CQC")
def row(name, v, scale, unit):
    r.line(f"{name:<14} {v[0]*scale:10.3f} {v[1]*scale:10.3f} {v[2]*scale:10.3f} "
           f"{m.combine(v,rule='ABS')*scale:8.3f} {m.combine(v)*scale:7.3f} {m.combine(v,rho,'CQC')*scale:7.3f} {unit}")
row("top disp.", u_top, 1000.0, "mm")
row("base shear", Vq, 1e-3, "kN")
# time-history reference by exact modal superposition
hist = [m.sdof_history(a, dt, wi, z) for wi in w]
th_top = np.max(np.abs(sum(Gam[i] * ph[2, i] * hist[i][0] for i in range(3))))
th_vb = np.max(np.abs(sum(Gam[i] * (kk[0] * ph[0, i]) * hist[i][0] for i in range(3))))
r.line()
r.kv("time history, top displacement", th_top * 1000, ".3f", "mm")
r.kv("time history, base shear", th_vb / 1e3, ".2f", "kN")
cq = m.combine(Vq, rho, "CQC") / 1e3
sr = m.combine(Vq) / 1e3
r.kv("CQC / history, base shear", cq / (th_vb / 1e3), ".4f")
r.kv("SRSS / history, base shear", sr / (th_vb / 1e3), ".4f")
r.kv("mode 1 alone / history", Vq[0] / 1e3 / (th_vb / 1e3), ".4f")
r.kv("total weight x Sa(T1)", float(mass.sum()) * sa[0] / 1e3, ".2f", "kN")
r.kv("total mass x PGA", float(mass.sum()) * c.PGA_G * G / 1e3, ".2f", "kN")
r.kv("sum of modal base shears", float(Vq.sum()) / 1e3, ".2f", "kN")
r.save(c.out("l_modal"))
c.publish(modal_sa1_g=sa[0] / G, modal_sa2_g=sa[1] / G, modal_sa3_g=sa[2] / G, modal_vb_cqc=cq, modal_vb_srss=sr, modal_vb_th=th_vb / 1e3,
          modal_utop_cqc=m.combine(u_top, rho, "CQC") * 1000, modal_utop_th=th_top * 1000, modal_vb1=Vq[0] / 1e3,
          modal_vb_total_sa1=float(mass.sum()) * sa[0] / 1e3, modal_vb_abs=m.combine(Vq, rule="ABS") / 1e3)
