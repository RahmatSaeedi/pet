"""Hand numbers of the first lessons and the data of the chapter's plots.
Output: expected/l_lessons.txt, diagrams/data/ch46-*.csv"""
import math

import numpy as np

import common as c
from common import Report, m
from l_vaultwall import wcsv


def run():
    rep = Report()
    g = m.g_n()
    P = c.PRIMER
    b1, b2, bl = P["band_mm"]
    rep.line("Lesson c: band and rod")
    s = P["band_force_N"] / (b1 * b2)
    e = P["band_stretch_mm"] / bl
    rep.kv("band stress (MPa)", s, ".3f")
    rep.kv("band strain", e, ".3f")
    rep.kv("band modulus (MPa)", s / e, ".3f")
    A = math.pi / 4 * P["rod_diameter_mm"] ** 2
    sr = P["rod_mass_kg"] * g / A
    rep.kv("rod area (mm2)", A, ".2f")
    rep.kv("rod stress (MPa)", sr, ".1f")
    rep.kv("rod strain", sr / (c.REIN["E_steel_GPa"] * 1e3), ".3e")
    ec = c.FCT / c.E_PA
    rep.kv("concrete strain at f_ct (1e-6)", ec * 1e6, ".1f")
    rep.kv("cooling that gives it when fully held (K)", ec / c.ALPHA, ".2f")
    rep.line("Lesson c-bend: plank, 1.0 m cantilever, 200 x 50 mm, 1 kN at the end")
    rep.kv("sigma = 6 M/(b t^2) (MPa)", 6 * 1000 / (0.2 * 0.05 ** 2) / 1e6, ".2f")
    h, t, L = c.POOL["depth_m"], c.POOL["wall_thickness_m"], c.POOL["half_length_m"]
    rep.line("Lesson c2: pool wall")
    for hh in (3.5, 7.0):
        rep.line(f"  h {hh:4.1f} m: p {m.p_hydro(hh)/1e3:7.2f} kPa F {m.force_per_width(hh)/1e3:7.2f} kN/m "
                 f"M {m.moment_per_width(hh)/1e3:7.2f} s {m.cantilever_stress(hh, t)/1e6:6.3f}")
    rep.kv("same water on the vault-thick wall (MPa)", m.cantilever_stress(h, c.T_VAULT) / 1e6, ".3f")
    rep.line("Lesson d2: bathtub 1.5 m long, 0.3 m deep; pool")
    rep.kv("T1 bathtub (s)", m.period_mode(1, 0.75, 0.3), ".3f")
    rep.kv("T1 bathtub shallow 2l/sqrt(gh) (s)", 1.5 * 2 / math.sqrt(g * 0.3), ".3f")
    rep.kv("T1 pool (s)", m.period_mode(1, L, h), ".3f")
    rep.kv("T1 pool deep-water rule 2 pi/sqrt(g k) (s)", 2 * math.pi / math.sqrt(g * math.pi / 2 / L), ".3f")
    a = m.diffusivity(c.K_C, c.RHO_C, c.CP) * 86400
    rep.line("Lesson e: times")
    for tt in (0.3, 1.0, 1.5, c.T_VAULT):
        rep.line(f"  t {tt:5.3f} m: t2/a {tt*tt/a:7.2f} d   t2/(pi2 a) {tt*tt/a/math.pi**2:7.3f} d")
    # ---- plots
    x = np.linspace(0, t, 61)
    Tw, Ta = c.TEMPS["water_C"], c.TEMPS["ambient_C"]
    t1 = t * t / math.pi ** 2 / a
    cols = []
    for tau in (0.3, 1.0, 3.0, 9.0):
        th = (Tw - Ta) * (1 - x / t)
        for n in range(1, 400):
            th = th - 2 * (Tw - Ta) / (n * math.pi) * np.sin(n * math.pi * x / t) * math.exp(-n * n * tau / t1)
        cols.append(Ta + th)
    fin = Tw + (Ta - Tw) * x / t
    wcsv("ch46-conduction.csv", ("x", "a", "b", "c", "d", "f"), zip(x, *cols, fin))
    mu = c.mu33("concrete", "1MeV")
    q0 = m.heating_rate(c.GAM["psi_mid_MeV_cm2_s"], m.muen_conc_cm())
    wcsv("ch46-gtemp.csv", ("x", "none", "mid", "ten"), zip(
        x, fin, m.T_profile(x, t, Tw, Ta, q0, c.K_C, mu * 100), m.T_profile(x, t, Tw, Ta, 10 * q0, c.K_C, mu * 100)))
    Y = c.LIFE["life_years"] * 365.25 * 86400
    xs = np.linspace(0, 100, 51)
    d0 = q0 / c.RHO_C * Y
    wcsv("ch46-life.csv", ("x", "far", "mid", "near"), zip(xs, *[f * d0 * np.exp(-mu * xs) for f in (0.01, 1, 100)]))
    w = np.linspace(0, 0.4, 41)
    q = [m.crack_flow_per_length(v * 1e-3, m.p_hydro(h), c.LEAK["viscosity_Pa_s"], t, c.LEAK["reduction_factor"]) * 86400e3 for v in w]
    wcsv("ch46-flow.csv", ("w", "q"), zip(w, q))
    # thermal stress in the free wall with the gamma source
    import l_extra
    z = np.linspace(0, t, 121)
    Ep = c.E_PA * c.MECH["creep_factor"]
    rows = [z]
    for td in (0.05, 1.0, 6.0):
        rows.append(m.thermal_stress_free(z, l_extra.shock_profile(z, td), Ep, c.NU, c.ALPHA) / 1e6)
    wcsv("ch46-shock.csv", ("x", "a", "b", "c"), zip(*rows))
    dT = m.adiabatic_rise(c.HYD["heat_kJ_per_kg_cement"], c.HYD["cement_kg_m3"], c.RHO_C, c.CP)
    td = np.linspace(0, 14, 71)
    th = c.HYD["tau_hydration_d"]
    wcsv("ch46-adiabatic.csv", ("d", "T", "r"), zip(td, dT * (1 - np.exp(-td / th)), dT / th * np.exp(-td / th)))
    # one drop of the first slice by hand: 10 cm slices, one hour
    rep.line("Lesson e: slice of 10 cm, one hour")
    rep.kv("Fo = a dt/dx2", a / 24 / 0.01, ".3f")
    rep.kv("heat stored per K in the slice (kJ/m2)", c.RHO_C * c.CP * 0.1 / 1e3, ".1f")
    rep.line("Lesson e: heat leaving the outer face, share of the steady 20.4 W/m2")
    tau1 = c.POOL["wall_thickness_m"] ** 2 / math.pi ** 2 / a
    for d in (1.0, 2.0, 4.3, 9.4):
        share = 1 + 2 * sum((-1) ** n * math.exp(-n * n * d / tau1) for n in range(1, 80))
        rep.line(f"  day {d:4.1f}: {share:.3f}")
    rep.line("Lesson e2: free wall, 18 K across 1.5 m, 7 m tall")
    kap = c.ALPHA * 18 / 1.5
    rep.kv("curvature (1/m)", kap, ".2e")
    rep.kv("lean of the free top, kappa h^2/2 (mm)", kap * 49 / 2 * 1e3, ".2f")
    rep.kv("moment that keeps it straight (kN m/m)", 1.575e3 * 1.5 ** 2 / 6, ".1f")
    rep.kv("own weight at the base (MPa)", c.RHO_C * m.g_n() * 7 / 1e6, ".3f")
    k1 = math.pi / 10
    rep.kv("pendulum with the period of the pool (m)", 1 / (k1 * math.tanh(7 * k1)), ".2f")
    import l_vaultwall as vw
    r = vw.report(vw.T_WALL)
    rep.line("Lesson i5: vault wall, stress added step by step, R 0.4")
    rep.kv("largest compression while heating (MPa)", r["stress"].min(), ".3f")
    rep.kv("tension added while cooling (MPa)", r["stress"][-1] - r["stress"].min(), ".3f")
    rep.kv("final (MPa)", r["stress"][-1], ".3f")
    rep.kv("heat made per m2 of wall (MJ/m2)", 122.5 * vw.T_WALL, ".0f")
    rep.kv("still in the wall at the mean peak (MJ/m2)", r["mean_peak"] * 2.024 * vw.T_WALL, ".0f")
    rep.kv("free shortening of a 10 m wall, mean peak (mm)", c.ALPHA * r["mean_peak"] * 1e4, ".2f")
    rep.save("companion/ch46/expected/l_lessons.txt")


if __name__ == "__main__":
    run()
