"""Lesson g-path: groundwater as a transport pathway: seepage velocity, retardation
and decay in transit for four example nuclides, and the effect of travel-time spread."""
import math

import numpy as np
from scipy import integrate

import common as c
import model as m
from homayoun.report import Report

T = c.R("transport")
YR = 365.25 * 86400.0
v = m.seepage_velocity(T["k_aquifer_m_s"], T["gradient"], T["n"])
t0 = T["distance_m"] / v
r = Report()
r.kv("hydraulic conductivity k", T["k_aquifer_m_s"], ".1e", "m/s")
r.kv("gradient i", T["gradient"], ".4f")
r.kv("Darcy flux k i", T["k_aquifer_m_s"] * T["gradient"], ".3e", "m/s")
r.kv("seepage velocity k i / n", v, ".4e", "m/s")
r.kv("seepage velocity", v * YR, ".3f", "m/yr")
r.kv("distance", T["distance_m"], ".0f", "m")
r.kv("water travel time t0 = L / v", t0 / YR, ".4f", "yr")
r.line()
r.line("nuclide  Kd mL/g   R      T1/2 yr     t = R t0 yr   log10(survive)")
res = {}
for nm in ("F-18", "H-3", "Co-60", "Zr-89"):
    Kd = T["Kd_mL_g"][nm]
    Rf = m.retardation(T["rho_b_kg_m3"], Kd, T["n"])
    th = c.half_life_s(nm)
    t = Rf * t0
    lam = math.log(2.0) / th
    lg = -lam * t / math.log(10.0)
    res[nm] = (Rf, th, t, lg)
    r.line(f"  {nm:<6}  {Kd:6.1f}  {Rf:7.2f}  {th / YR:10.5f}  {t / YR:11.3f}   {lg:12.4f}")
r.line()
r.line("Jensen: mean of exp(-lam T) over a spread of travel times vs exp(-lam mean T)")
r.line("(lognormal T with the same mean R t0; CV = standard deviation / mean)")
r.line("  CV     H-3 ratio     Co-60 ratio")
rat = {}
for cv in (0.1, 0.25, 0.5):
    out = []
    for nm in ("H-3", "Co-60"):
        Rf, th, t, lg = res[nm]
        lam = math.log(2.0) / th
        s2 = math.log(1 + cv * cv)
        mu = math.log(t) - s2 / 2
        f = lambda x: math.exp(-lam * math.exp(x)) * math.exp(-(x - mu) ** 2 / (2 * s2)) / math.sqrt(2 * math.pi * s2)
        val, _ = integrate.quad(f, mu - 12 * math.sqrt(s2), mu + 12 * math.sqrt(s2), epsabs=0.0, epsrel=1e-10, limit=400)
        out.append(val / math.exp(-lam * t))
        rat[(nm, cv)] = out[-1]
    r.line(f"  {cv:4.2f}  {out[0]:12.5g}  {out[1]:14.6g}")
r.save(c.out("l_g_path"))
c.publish(v_seep_m_s=v, v_seep_m_yr=v * YR, t0_yr=t0 / YR, R_Co60=res["Co-60"][0], R_Zr89=res["Zr-89"][0], t_Co60_yr=res["Co-60"][2] / YR,
          t_Zr89_yr=res["Zr-89"][2] / YR, lg_H3=res["H-3"][3], lg_Co60=res["Co-60"][3], lg_F18=res["F-18"][3], lg_Zr89=res["Zr-89"][3],
          surv_H3=10 ** res["H-3"][3], jensen_H3_cv05=rat[("H-3", 0.5)], jensen_Co_cv05=rat[("Co-60", 0.5)], jensen_Co_cv025=rat[("Co-60", 0.25)],
          jensen_Co_cv01=rat[("Co-60", 0.1)], jensen_H3_cv01=rat[("H-3", 0.1)])
