"""Lessons f, f2: gamma heating of the concrete wall and its temperature.
Output: expected/l_heating.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m

TAG = "1MeV"


def case(psi, with_B=False, n=3001):
    t = c.POOL["wall_thickness_m"]
    mu_cm = c.mu33("concrete", TAG)
    muen = m.muen_conc_cm()
    q0 = m.heating_rate(psi, muen)
    return t, mu_cm, muen, q0


def run():
    t = c.POOL["wall_thickness_m"]
    mu_cm = c.mu33("concrete", TAG)
    muen = m.muen_conc_cm()
    Tw, Ta = c.TEMPS["water_C"], c.TEMPS["ambient_C"]
    rep = Report()
    rep.line("Lessons f, f2: gamma heating, 1 MeV photons, ordinary concrete")
    rep.kv("mu (Ch 33, no coherent) 1/cm", mu_cm, ".5f")
    rep.kv("mu_en/rho (NIST) cm2/g", muen / 2.3, ".5f")
    rep.kv("mu_en 1/cm", muen, ".5f")
    rep.kv("mu_en/mu (fraction absorbed locally)", muen / mu_cm, ".4f")
    rep.kv("relaxation length 1/mu (cm)", 1.0 / mu_cm, ".3f")
    rep.line("")
    rep.line("psi (MeV/cm2/s)   q0 (W/m3)   c = q0/(k mu^2) (K)   dose rate q0/rho (Gy/s)")
    for key in ("psi_far_MeV_cm2_s", "psi_mid_MeV_cm2_s", "psi_near_MeV_cm2_s"):
        psi = c.GAM[key]
        q0 = m.heating_rate(psi, muen)
        cc = q0 / (c.K_C * (mu_cm * 100.0) ** 2)
        rep.line(f"{psi:12.1e}  {q0:12.4g}  {cc:14.4g}  {q0 / c.RHO_C:14.4g}")
    rep.line("")
    mu_m = mu_cm * 100.0
    x = np.linspace(0.0, t, 1501)
    rep.line("temperature profile (degC), faces %.0f / %.0f, mid case" % (Tw, Ta))
    psi = c.GAM["psi_mid_MeV_cm2_s"]
    q0 = m.heating_rate(psi, muen)
    T0 = m.T_profile(x, t, Tw, Ta, 0.0, c.K_C, mu_m)
    T1 = m.T_profile(x, t, Tw, Ta, q0, c.K_C, mu_m)
    rep.line("x (m)   no heating   with heating   excess")
    for xx in (0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5):
        i = int(round(xx / t * (len(x) - 1)))
        rep.line(f"{xx:6.2f}   {T0[i]:9.3f}   {T1[i]:11.3f}   {T1[i] - T0[i]:7.3f}")
    ip = int(np.argmax(T1))
    rep.kv("hottest point depth (m)", x[ip], ".4f")
    rep.kv("hottest temperature (degC)", T1[ip], ".3f")
    # location of the maximum from T' = 0 (closed form check)
    cc = q0 / (c.K_C * mu_m ** 2)
    slope0 = (Ta - Tw) / t + cc * (mu_m - (1 - math.exp(-mu_m * t)) / t)
    rep.kv("T'(0) from the formula (K/m)", slope0, ".4f")
    rep.kv("T'(0) numerical (K/m)", (-3.0 * T1[0] + 4.0 * T1[1] - T1[2]) / (2.0 * (x[1] - x[0])), ".4f")
    slopeL = (Ta - Tw) / t - cc * (1 - math.exp(-mu_m * t)) / t + cc * mu_m * math.exp(-mu_m * t)
    rep.kv("heat flux leaving through the water face (W/m2)", c.K_C * slope0, ".3f")
    rep.kv("heat flux leaving through the air face (W/m2)", -c.K_C * slopeL, ".3f")
    rep.kv("sum of the two faces (W/m2)", c.K_C * slope0 - c.K_C * slopeL, ".3f")
    rep.kv("integral of q over the wall q0 (1-e^-mu t)/mu (W/m2)",
           q0 * (1 - math.exp(-mu_m * t)) / mu_m, ".3f")
    xstar = -math.log(((Tw - Ta) + cc * (1 - math.exp(-mu_m * t))) / t / (cc * mu_m)) / mu_m
    rep.kv("hot point from T' = 0 (closed form) (m)", xstar, ".5f")
    rep.line("")
    rep.line("stress, curvature prevented, effective modulus (MPa)")
    Ep = c.E_PA * c.MECH["creep_factor"]
    for lab, T in (("no heating", T0), ("mid heating", T1)):
        sr = m.thermal_stress_bending_restrained(x, T, Ep, c.NU, c.ALPHA)
        sf = m.thermal_stress_free(x, T, Ep, c.NU, c.ALPHA)
        rep.line(f"{lab:<12} clamped in {sr[0] / 1e6:7.3f} out {sr[-1] / 1e6:7.3f}"
                 f" | free in {sf[0] / 1e6:7.3f} out {sf[-1] / 1e6:7.3f}")
    rep.line("")
    rep.line("near case, same wall: temperature maximum and the hot depth")
    q0n = m.heating_rate(c.GAM["psi_near_MeV_cm2_s"], muen)
    Tn = m.T_profile(x, t, Tw, Ta, q0n, c.K_C, mu_m)
    rep.kv("hottest temperature (degC)", float(Tn.max()), ".2f")
    rep.kv("at depth (m)", float(x[int(np.argmax(Tn))]), ".4f")
    rep.line("")
    rep.line("buildup bracket for the heating at depth (Ch 33 air-kerma table, 1 MeV)")
    rep.line("mfp   B(concrete)  B(iron)  heating primary only, with B(conc), ratio")
    for n in (1, 2, 4, 7, 10):
        bc = c.buildup_at("concrete", TAG, n)
        bi = c.buildup_at("iron", TAG, n)
        rep.line(f"{n:3d}   {bc:10.3f}  {bi:7.3f}   {math.exp(-n):10.4e}  {bc * math.exp(-n):10.4e}  {bc:6.2f}")
    rep.save("companion/ch46/expected/l_heating.txt")


if __name__ == "__main__":
    run()
