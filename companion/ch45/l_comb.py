"""Lesson f-comb: ABS, SRSS, CQC, and the closely spaced pair."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

t, a, dt = c.motion()
z = 0.05
r = Report()
r.line("correlation coefficient of two modal responses, zeta = 0.05 both")
r.line("w_j/w_i   closed form   white-noise integral   difference")
rows = []
for q in (1.0, 1.02, 1.04, 1.10, 1.25, 1.50, 2.0, 3.0):
    cf = m.cqc_rho(0, z, z, 1.0, q)
    nu = m.rho_white_noise(1.0, q, z, z, n=800001, span=60.0)
    rows.append((q, cf, nu))
    r.line(f"{q:7.2f} {cf:12.6f} {nu:18.6f} {nu-cf:14.2e}")
r.line()
r.line("effect of damping on rho at frequency ratio 1.10")
for zz in (0.01, 0.02, 0.05, 0.10):
    r.line(f"  zeta {zz:4.2f}: rho = {m.cqc_rho(0, zz, zz, 1.0, 1.10):.4f}")
r.line()
cm = c.R("close_modes")
Mx = np.diag(cm["m_kg"])
kc = cm["kc_N_m"]
k1, k2 = cm["k_N_m"]
Kx = np.array([[k1 + kc, -kc], [-kc, k2 + kc]])
w, ph = m.modes(Mx, Kx)
Gam, me = m.participation(Mx, ph)
r.kv("closely spaced pair f1", w[0] / 2 / math.pi, ".4f", "Hz")
r.kv("f2", w[1] / 2 / math.pi, ".4f", "Hz")
r.kv("frequency ratio", w[1] / w[0], ".4f")
r.kv("effective mass fractions", me[0] / sum(cm["m_kg"]), ".4f")
r.kv("mode 2", me[1] / sum(cm["m_kg"]), ".4f")
hist = [m.sdof_history(a, dt, wi, z) for wi in w]
V = [Gam[i] * (k1 * ph[0, i] + k2 * ph[1, i]) * np.max(np.abs(hist[i][0])) for i in range(2)]
rho = [[m.cqc_rho(0, z, z, w[i], w[j]) for j in range(2)] for i in range(2)]
th = float(np.max(np.abs(sum(Gam[i] * (k1 * ph[0, i] + k2 * ph[1, i]) * hist[i][0] for i in range(2)))))
r.kv("rho_12 closed form", rho[0][1], ".4f")
r.kv("rho_12 white-noise integral", m.rho_white_noise(w[0], w[1], z, z, n=800001, span=60.0), ".4f")
r.line("ground reaction (kN): mode 1, mode 2")
r.line(f"  {V[0]/1e3:9.2f} {V[1]/1e3:9.2f}")
res = {"ABS": m.combine(V, rule="ABS"), "SRSS": m.combine(V), "CQC": m.combine(V, rho, "CQC")}
for k_, v in res.items():
    r.kv(f"{k_}", v / 1e3, ".2f", "kN")
    r.kv(f"{k_} / history", v / th, ".4f")
r.kv("history (exact superposition)", th / 1e3, ".2f", "kN")
r.save(c.out("l_comb"))
c.publish(comb_rho_104=m.cqc_rho(0, z, z, 1.0, 1.04), comb_rho_104_num=rows[2][2], comb_rho_110=rows[3][1], comb_rho_110_num=rows[3][2],
          comb_rho_200=rows[6][1], comb_close_ratio=w[1] / w[0], comb_abs=res["ABS"] / 1e3, comb_srss=res["SRSS"] / 1e3,
          comb_cqc=res["CQC"] / 1e3, comb_th=th / 1e3, comb_rho12=rho[0][1])
