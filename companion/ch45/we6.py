"""WE 45-6: soil-structure interaction, concept level: period and damping from a column-of-soil model."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

t, a, dt = c.motion()
G = c.G
S = c.R("soil")
rho, nu, R_, H = S["rho_kg_m3"], S["nu"], S["radius_m"], S["depth_m"]
mm_, T, h = S["m_struct_kg"], S["T_fixed_s"], S["h_eff_m"]
# [start: solve]
w = 2 * math.pi / T
k = mm_ * w * w
A = math.pi * R_ ** 2
I = math.pi * R_ ** 4 / 4
r = Report()
r.line("Vs     G Pa       ks N/m      k_th N m/rad   T~ s    zeta~   Sa g")
out = {}
w0 = w
sa0 = w0 * w0 * m.sdof_peaks(a, dt, w0, 0.05)[0] / G
for vs in c.R("we_soil_cases")["vs_m_s"]:
    Gs = m.soil_G(rho, vs)
    ks = m.k_horizontal(Gs, R_, H)
    kth = m.k_rocking(Gs, nu, R_, H)
    Tt = m.period_ssi(T, k, h, ks, kth)
    vp = math.sqrt(m.constrained_modulus(Gs, nu) / rho)
    mf = 0.05 * mm_
    M, C, K = m.ssi_matrices(mm_, mf, mf * R_ ** 2 / 2, h, k,
                             2 * 0.05 * mm_ * w, ks, rho * vs * A,
                             kth, rho * vp * I)
    f, z = m.complex_modes(M, C, K)
    wf = 2 * math.pi * f
    sa = wf ** 2 * m.sdof_peaks(a, dt, wf, z)[0] / G
    out[vs] = (Gs, ks, kth, Tt, z, sa, f)
    r.line(f"{vs:4.0f} {Gs:10.3e} {ks:11.4e} {kth:13.4e}"
           f" {1/f:8.4f} {z:7.4f} {sa:7.4f}")
r.line()
r.kv("fixed base: T, Sa", T, ".4f", "s")
r.kv("fixed base Sa", sa0, ".4f", "g")
r.kv("base shear and Sa: SSI (Vs 400) / fixed", out[400.0][5] / sa0, ".4f")
r.kv("T~/T from the formula, Vs = 400", out[400.0][3] / T, ".4f")
r.kv("f from the complex eigenvalue, Vs = 400", out[400.0][6], ".4f", "Hz")
# [end: solve]
r.save(c.out("we6"))
c.publish(we6_Tt_400=out[400.0][3], we6_f_400=out[400.0][6], we6_z_400=out[400.0][4], we6_sa_400=out[400.0][5], we6_sa_fixed=sa0,
          we6_sa_300=out[300.0][5], we6_sa_600=out[600.0][5], we6_ratio=out[400.0][5] / sa0)
