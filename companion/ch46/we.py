"""Worked examples 46-1 to 46-7, with inputs of their own (stated in each example, teaching values).
Output: expected/we1.txt ... we7.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
import l_hdc
import l_vaultwall as vw
from common import Report, m

G = m.g_n()
EE = c.E_PA * c.MECH["creep_factor"] / (1 - c.NU)


def save(rep, n):
    rep.save(f"companion/ch46/expected/we{n}.txt")


def we1():
    L, h, b, si, sc = 4.0, 6.0, 3.0, 0.25, 0.08
    r = Report()
    r.line("WE 46-1: pool 2L = 8 m, h = 6 m, b = 3 m")
    k = m.k_n(1, L)
    M = 1000 * 2 * L * h * b
    mi, m1 = m.mass_impulsive_ratio_series(L, h), m.mass_mode_ratio(1, L, h)
    r.kv("k1 (1/m), k1 h", k, ".4f")
    r.kv("k1 h", k * h, ".4f")
    r.kv("tanh", math.tanh(k * h), ".4f")
    r.kv("omega1", m.omega_mode(1, L, h), ".4f")
    r.kv("T1 (s)", m.period_mode(1, L, h), ".3f")
    r.kv("deep-water rule (s)", 2 * math.pi / math.sqrt(G * k), ".3f")
    r.kv("mass (t)", M / 1e3, ".1f")
    r.kv("m1/M", m1, ".4f")
    r.kv("Mi/M", mi, ".4f")
    r.kv("Vi (kN)", mi * M * si * G / 1e3, ".1f")
    r.kv("Vc (kN)", m1 * M * sc * G / 1e3, ".1f")
    r.kv("SRSS (kN)", math.hypot(mi * si, m1 * sc) * M * G / 1e3, ".1f")
    r.kv("rise (m)", m.eta_wall_max(L, sc), ".3f")
    r.kv("pressure at the base, impulsive (kPa)", m.p_imp_profile(0.0, L, h, si * G) / 1e3, ".2f")
    r.kv("hydrostatic base (kPa)", m.p_hydro(h) / 1e3, ".2f")
    save(r, 1)


def we2():
    t, h, Tw, Ta = 0.4, 3.0, 45.0, 15.0
    r = Report()
    r.line("WE 46-2: tank wall 0.4 m, water 3 m at 45 C, air 15 C")
    r.kv("tau1 (d)", t * t / math.pi ** 2 / (m.diffusivity(c.K_C, c.RHO_C, c.CP) * 86400), ".3f")
    r.kv("flux (W/m2)", c.K_C * (Tw - Ta) / t, ".1f")
    r.kv("thermal stress (MPa)", EE * c.ALPHA * (Tw - Ta) / 2 / 1e6, ".3f")
    r.kv("moment (kN m/m)", m.moment_per_width(h) / 1e3, ".2f")
    r.kv("water stress (MPa)", m.cantilever_stress(h, t) / 1e6, ".3f")
    x = np.linspace(0, t, 201)
    s = m.thermal_stress_bending_restrained(x, Tw + (Ta - Tw) * x / t, c.E_PA * c.MECH["creep_factor"], c.NU, c.ALPHA)
    r.kv("program outer face (MPa)", s[-1] / 1e6, ".3f")
    r.kv("free top edge, horizontal, one direction held (MPa)",
         c.E_PA * c.MECH["creep_factor"] * c.ALPHA * (Tw - Ta) / 2 / 1e6, ".3f")
    r.kv("free top edge, vertical stress (MPa)", 0.0, ".1f")
    save(r, 2)


def we3():
    t, psi, Tw, Ta = 1.0, 3e11, 35.0, 25.0
    r = Report()
    r.line("WE 46-3: wall 1.0 m, psi 3e11, faces 35 / 25 C")
    mu = c.mu33("concrete", "1MeV") * 100
    q0 = m.heating_rate(psi, m.muen_conc_cm())
    x = np.linspace(0, t, 4001)
    T = m.T_profile(x, t, Tw, Ta, q0, c.K_C, mu)
    r.kv("q0 (W/m3)", q0, ".1f")
    r.kv("heat per m2 (W/m2)", q0 / mu, ".1f")
    r.kv("c (K)", q0 / c.K_C / mu ** 2, ".3f")
    r.kv("T at 0.15 m (C)", float(np.interp(0.15, x, T)), ".2f")
    r.kv("Tmax (C)", T.max(), ".2f")
    r.kv("at (m)", x[T.argmax()], ".3f")
    r.kv("dose in 40 a (Gy)", q0 / c.RHO_C * c.LIFE["life_years"] * vw.SEC_A, ".3e")
    for p in (1e12, 1e13):
        T2 = m.T_profile(x * 1.5, 1.5, 38.0, 20.0, m.heating_rate(p, m.muen_conc_cm()), c.K_C, mu)
        r.line(f"lesson wall, psi {p:.0e}: Tmax {T2.max():.2f} C at {1.5 * x[T2.argmax()]:.3f} m")
    save(r, 3)


def we4():
    f, TT = 0.6, 1e-3
    r = Report()
    r.line("WE 46-4: iron share 0.6, transmission 1e-3, 1 MeV, narrow beam")
    med, rho = m.hdc_medium(f)
    med0, rho0 = m.hdc_medium(0.0)
    mu, mu0 = float(med.mu(1.0, "total")), float(med0.mu(1.0, "total"))
    x, x0 = math.log(1 / TT) / mu, math.log(1 / TT) / mu0
    r.kv("iron mu/rho (cm2/g)", c.mu33("iron", "1MeV") / m._rho_iron(), ".5f")
    r.kv("density (g/cm3)", rho, ".3f")
    r.kv("mu (1/cm)", mu, ".4f")
    r.kv("thickness (cm)", x, ".2f")
    r.kv("ordinary (cm)", x0, ".2f")
    r.kv("mass ratio", x * rho / x0 / rho0, ".4f")
    r.kv("mass (kg/m2)", x * rho * 10, ".1f")
    r.kv("ordinary mass (kg/m2)", x0 * rho0 * 10, ".1f")
    r.kv("break-even cost ratio", x0 / x, ".3f")
    bt = lambda q: c.buildup_at("concrete", "1MeV", min(max(q, 1.0), 10.0))
    r.kv("with concrete buildup, T=1e-2 (ratio)", l_hdc.thickness_cm(mu, bt) / l_hdc.thickness_cm(mu0, bt), ".4f")
    save(r, 4)


def we5():
    C, T0, L, R = 320.0, 15.0, 1.2, 0.3
    r = Report()
    r.line("WE 46-5: slab wall 1.2 m, cement 320 kg/m3, placed at 15 C, air 15 C")
    dT = m.adiabatic_rise(c.HYD["heat_kJ_per_kg_cement"], C, c.RHO_C, c.CP)
    r.kv("adiabatic rise (K)", dT, ".2f")
    r.kv("after 2 d adiabatic (K)", dT * (1 - math.exp(-2 / 1.5)), ".2f")
    t, P, mean = vw.solve(L, c.K_C, c.RHO_C * c.CP, dT, c.HYD["tau_hydration_d"])
    r.kv("centre peak (K)", P[:, 30].max(), ".2f")
    r.kv("at (d)", t[P[:, 30].argmax()], ".2f")
    r.kv("mean peak (K)", mean.max(), ".2f")
    r.kv("held strain, R 0.3 (1e-6)", vw.RELAX * R * c.ALPHA * mean.max() * 1e6, ".1f")
    r.kv("run length (d)", t[-1], ".1f")
    a = m.diffusivity(c.K_C, c.RHO_C, c.CP) * 86400
    r.kv("time constant with film (d)", (L + 2 * c.K_C / vw.H_F) ** 2 / math.pi ** 2 / a, ".2f")
    save(r, 5)


def we6():
    phi, rs, h, t = 0.012, 0.015, 4.0, 0.4
    r = Report()
    r.line("WE 46-6: bar 12 mm, ratio 0.015, tank wall 0.4 m, 4 m of water")
    tb, Es = c.REIN["bond_stress_MPa"] * 1e6, c.REIN["E_steel_GPa"] * 1e9
    lt = m.transfer_length(phi, c.FCT, rs, tb)
    s2 = m.first_crack_steel_stress(c.FCT, rs, Es / c.E_PA)
    w = lt * s2 / Es
    r.kv("l_t (mm)", lt * 1e3, ".1f")
    r.kv("steel stress (MPa)", s2 / 1e6, ".1f")
    r.kv("w (mm)", w * 1e3, ".4f")
    for z in (0.04, 0.05, 0.125):
        q = m.crack_flow_per_length(w, m.p_hydro(h), c.LEAK["viscosity_Pa_s"], t, z) * 86400e3
        r.kv(f"flow, zeta {z:g} (L/d per m)", q, ".1f")
    save(r, 6)


def we7():
    r = Report()
    r.line("WE 46-7: liner 3 mm, water and steel 20 -> 45 C, concrete face to 32.5 C")
    l = c.LINER
    E, nu, al = l["E_GPa"] * 1e9, l["nu"], l["alpha_per_K"]
    for lab, dc in (("concrete follows fully", 25.0), ("concrete rises 12.5 K", 12.5)):
        e = al * 25.0 - c.ALPHA * dc
        r.line(f"{lab}: strain {e * 1e6:.1f}e-6, stress {E / (1 - nu) * e / 1e6:.1f} MPa, "
               f"b {m.buckling_spacing(3.0, e, nu):.0f} mm")
    save(r, 7)


if __name__ == "__main__":
    for f in (we1, we2, we3, we4, we5, we6, we7):
        f()
