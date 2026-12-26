"""Lesson f3: accumulated gamma dose and fast fluence in the wall over its
life, against the two COMPARISON scales of A-1531/A-1532.  Output: expected/l_effects.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m

SEC_YEAR = 365.25 * 86400.0


def run():
    L = c.LIFE
    T = L["life_years"] * SEC_YEAR
    mu_cm = c.mu33("concrete", "1MeV")
    muen = m.muen_conc_cm()
    rep = Report()
    rep.line("Lesson f3: %.0f-year accumulation in the wall (1 MeV, concrete)" % L["life_years"])
    rep.kv("life (s)", T, ".4e")
    rep.line("")
    rep.line("face case   dose rate (Gy/s)   life dose (Gy)   / 1e8 Gy")
    for key, lab in (("psi_far_MeV_cm2_s", "far"), ("psi_mid_MeV_cm2_s", "mid"), ("psi_near_MeV_cm2_s", "near")):
        q = m.heating_rate(c.GAM[key], muen)
        dr = q / c.RHO_C
        rep.line(f"{lab:<6}  {dr:16.4e}  {dr * T:15.4e}  {dr * T / c.DOSE_SCALE:9.4f}")
    rep.line("")
    rep.line("mid case: dose absorbed in ONE year, and the adiabatic rise it implies")
    qm = m.heating_rate(c.GAM["psi_mid_MeV_cm2_s"], muen) / c.RHO_C
    rep.kv("dose in one year (Gy)", qm * SEC_YEAR, ".4e")
    rep.kv("if none left (adiabatic) dT per year (K)", qm * SEC_YEAR / c.CP, ".4e")
    rep.kv("volumetric heating q0 at the face (W/m3)", m.heating_rate(
        c.GAM["psi_mid_MeV_cm2_s"], muen), ".2f")
    rep.line("")
    qn = m.heating_rate(c.GAM["psi_near_MeV_cm2_s"], muen) / c.RHO_C
    rep.kv("near: time to reach 1e8 Gy at the face (a)", c.DOSE_SCALE / qn / SEC_YEAR, ".3f")
    depth = math.log(qn * T / c.DOSE_SCALE) / mu_cm
    rep.kv("near: primary-only depth where life dose = 1e8 Gy (cm)", depth, ".2f")
    rep.kv("same, in mean free paths", depth * mu_cm, ".3f")
    # same depth with the Chapter 33 concrete buildup (an estimate, not a bound):
    target = c.DOSE_SCALE / (qn * T)
    lo, hi = 1.0, 10.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if c.buildup_at("concrete", "1MeV", mid) * math.exp(-mid) > target:
            lo = mid
        else:
            hi = mid
    rep.kv("near: depth with B(concrete), air-kerma table (mfp)", lo, ".3f")
    rep.kv("same depth (cm)", lo / mu_cm, ".2f")
    rep.kv("ratio to the primary-only depth", lo / (depth * mu_cm), ".3f")
    rep.line("")
    rep.line("sensitivity of the near case to the life, primary-only depth")
    for yrs in (20.0, 40.0, 80.0):
        Dl = qn * yrs * SEC_YEAR
        dx = math.log(Dl / c.DOSE_SCALE) / mu_cm
        rep.line(f"  life {yrs:4.0f} a: face dose {Dl:.4e} Gy, depth {dx:6.2f} cm")
    rep.kv("depth per decade of dose, ln(10)/mu (cm)", math.log(10.0) / mu_cm, ".3f")
    rep.kv("depth per doubling of life, ln(2)/mu (cm)", math.log(2.0) / mu_cm, ".3f")
    qmid = m.heating_rate(c.GAM["psi_mid_MeV_cm2_s"], muen) / c.RHO_C
    rep.kv("face flux whose life dose = 1e8 Gy (MeV/cm2/s)",
           c.GAM["psi_mid_MeV_cm2_s"] * c.DOSE_SCALE / (qmid * T), ".4e")
    rep.line("")
    fl = L["fast_flux_cm2_s"] * T
    F = c.FLUENCE_SCALE_CM2
    rep.line(f"fast fluence scale: Chapter 24 materials24.concrete_field, tag "
             f"{c.FLUENCE_SCALE_TAG}, {c.FAST_BASIS}")
    rep.kv("fluence scale (n/cm2)", F, ".3e")
    rep.kv("fast fluence over life, flux 1e8 at 100 % time (n/cm2)", fl, ".4e")
    rep.kv("fraction of the scale", fl / F, ".4f")
    rep.kv("flux that would reach the scale in life (n/cm2/s)", F / T, ".3e")
    rep.line("")
    rep.line("against Chapter 24's own route to the same scale")
    rep.kv("Chapter 24 seconds at power in 40 a (s)", c.SEC_AT_POWER24, ".4e")
    avail = c.SEC_AT_POWER24 / T
    rep.kv("ratio to our 100 % time = at-power fraction", avail, ".4f")
    rep.kv("flux that would reach the scale in Chapter 24's time", F / c.SEC_AT_POWER24, ".3e")
    rep.kv("ratio of the two fluxes", (F / c.SEC_AT_POWER24) / (F / T), ".4f")
    rep.kv("1 / at-power fraction", 1.0 / avail, ".4f")
    x_w = c.RELAX_CM24 * math.log(c.PHI_EDGE24 / L["fast_flux_cm2_s"])
    rep.kv("Chapter 24 core-edge fast flux (n/cm2/s)", c.PHI_EDGE24, ".4e")
    rep.kv("Chapter 24 relaxation length in water (cm)", c.RELAX_CM24, ".2f")
    rep.kv("water depth at which that model gives our 1e8 (cm)", x_w, ".1f")
    rep.kv("fluence over life of our flux, at Chapter 24's time (n/cm2)",
           L["fast_flux_cm2_s"] * c.SEC_AT_POWER24, ".4e")
    rep.kv("same as a fraction of the scale", L["fast_flux_cm2_s"] * c.SEC_AT_POWER24 / F, ".4f")
    rep.save("companion/ch46/expected/l_effects.txt")


if __name__ == "__main__":
    run()
