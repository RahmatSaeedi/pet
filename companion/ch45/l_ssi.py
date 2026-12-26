"""Lessons h-ssi: the column-of-soil model, period lengthening, radiation damping."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

S = c.R("soil")
rho, nu, R_, H = S["rho_kg_m3"], S["nu"], S["radius_m"], S["depth_m"]
mm_, T, h = S["m_struct_kg"], S["T_fixed_s"], S["h_eff_m"]
w = 2 * math.pi / T
k = mm_ * w * w
A = math.pi * R_ ** 2
I = math.pi * R_ ** 4 / 4
r = Report()
r.kv("structure stiffness k = m w^2", k, ".4e", "N/m")
r.kv("footing area", A, ".3f", "m2")
r.kv("footing inertia I = pi R^4/4", I, ".2f", "m4")
r.kv("constrained modulus / G (nu=0.35)", m.constrained_modulus(1.0, nu), ".5f")
r.line()
r.line("Vs     G MPa    ks N/m     k_theta N m/rad   k/ks  k h2/kth  T~/T")
rows = []
t, a, dt = c.motion()
for vs in S["vs_cases_m_s"]:
    Gs = m.soil_G(rho, vs)
    ks = m.k_horizontal(Gs, R_, H)
    kth = m.k_rocking(Gs, nu, R_, H)
    Tt = m.period_ssi(T, k, h, ks, kth)
    r.line(f"{vs:4.0f} {Gs/1e6:8.1f} {ks:11.4e} {kth:13.4e} {k/ks:7.4f} {k*h*h/kth:8.4f} {Tt/T:7.4f}")
    rows.append((vs, Gs, ks, kth, Tt))
r.line()
r.line("radiation damping c = rho V A (translation), rho V_p I (rocking)")
r.line("Vs    c_s N s/m   c_th N m s    f_eig  zeta_eig  zeta_energy  f_T~")
res = []
for vs, Gs, ks, kth, Tt in rows:
    vp = math.sqrt(m.constrained_modulus(Gs, nu) / rho)
    cs = rho * vs * A
    cth = rho * vp * I
    mf = 0.05 * mm_
    Jf = mf * R_ ** 2 / 2
    cstr = 2 * 0.05 * mm_ * w
    M, C, K = m.ssi_matrices(mm_, mf, Jf, h, k, cstr, ks, cs, kth, cth)
    f, zeta = m.complex_modes(M, C, K)
    ze, fe = m.energy_weighted_zeta(M, C, K, k, cstr, ks, cs, kth, cth, h)
    res.append((vs, f, zeta, ze, Tt))
    r.line(f"{vs:4.0f} {cs:11.3e} {cth:11.3e} {f:8.4f} {zeta:9.4f} {ze:11.4f} {1/Tt:7.4f}")
r.line()
r.line("spectral acceleration the structure would see (Sa of the Chapter 45 record, g)")
r.line("Vs     T s     zeta    Sa g    Sa / Sa(fixed base)")
w0 = 2 * math.pi / T
sa0 = w0 * w0 * m.sdof_peaks(a, dt, w0, 0.05)[0] / c.G
r.line(f"fixed {T:6.4f}  0.0500 {sa0:7.4f} {1.0:10.4f}")
out = []
for vs, f, zeta, ze, Tt in res:
    ww = 2 * math.pi * f
    sa = ww * ww * m.sdof_peaks(a, dt, ww, zeta)[0] / c.G
    out.append(sa)
    r.line(f"{vs:4.0f} {1/f:8.4f} {zeta:7.4f} {sa:7.4f} {sa/sa0:10.4f}")
r.save(c.out("l_ssi"))
c.publish(ssi_k=k, ssi_Tt_200=rows[0][4], ssi_Tt_400=rows[1][4], ssi_Tt_800=rows[2][4], ssi_zeta_400=res[1][2], ssi_ze_400=res[1][3],
          ssi_f_400=res[1][1], ssi_zeta_200=res[0][2], ssi_zeta_800=res[2][2], ssi_sa_fixed=sa0, ssi_sa_200=out[0], ssi_sa_400=out[1],
          ssi_sa_800=out[2], ssi_k_over_ks_400=k / rows[1][2], ssi_krot_400=k * h * h / rows[1][3])
