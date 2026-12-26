"""Chapter 24, group d (aluminium alloys): outputs of lessons d-alloys and
d-transmutation, plot data of figure ch24-silicon.

    python companion/ch24/lessons_d.py
"""
from __future__ import annotations

import numpy as np

from common import R, Report, write_csv, model, nuc, endf, edges, \
    core_fast_spectrum, ds2_year, position_phi_th
from lessons_b import nist_log_fit, alloy_sigma_a

M_SI = 28.0855      # CIAAW standard atomic weight


def alloys() -> Report:
    r = Report()
    r.line("Lesson d-alloys: 6061-T6 and 1100 aluminium at 293 K")
    fits = R("materials24.al6061_nist_fits")
    k6061 = nist_log_fit(fits["k_log_coeffs"], 293.0)
    k1100 = nist_log_fit(R("materials24.al1100_nist_k"), 293.0)
    r.kv("k, 6061-T6 (NIST fit)", k6061, ".1f", "W/(m K)")
    r.kv("k, 1100 (NIST fit)", k1100, ".1f", "W/(m K)")
    r.kv("ratio 6061 / 1100", k6061 / k1100, ".3f")
    rho = R("materials06.density_Al")
    mid = R("ch24.alloy_midpoints")["al6061"]
    s_al = alloy_sigma_a(rho, {}, "Al")
    s_6061 = alloy_sigma_a(rho, mid, "Al")
    r.kv("Sigma_a pure Al", s_al, ".5f", "1/cm")
    r.kv("Sigma_a 6061 (mid composition)", s_6061, ".5f", "1/cm")
    r.kv("6061 / Al", s_6061 / s_al, ".4f")
    # share of the 6061 extra absorption by element
    sa = R("materials24.sears_elements")
    aw = nuc()["atomic_weight"]
    molar = {"Mg": 24.305, "Cr": 51.996}
    added = 0.0
    for el in ("Mg", "Si", "Cu", "Cr"):
        m = aw[el]["value"] if el in aw else molar[el]
        a = rho * mid[el] / 100 / m * model.N_A * sa[el] * 1e-24
        added += a
        r.kv(f"  {el} {mid[el]:.3f} wt % adds", a, ".2e", "1/cm")
    r.kv("  sum added by the four elements", added, ".2e", "1/cm")
    r.kv("  aluminium they displace removes", -(s_al - (s_6061 - added)), ".2e", "1/cm")
    r.kv("  net change 6061 - Al", s_6061 - s_al, ".2e", "1/cm")
    tm = R("materials24.al_melting_C")
    r.kv("pure Al melting (ITS-90)", tm, ".3f", "C")
    r.kv("fuel-plate clad solidus (NUREG-1313)", R("materials24.clad_solidus_K") - 273.15, ".0f", "C")
    return r


def silicon() -> Report:
    """Si from Al-27(n,g) at the Chapter 6 teaching positions (Hogdahl)."""
    al = nuc()["neutron_xs"]["nuclides"]["Al-27"]
    s0, i0 = al["sigma_g"]["value"], al["I_g"]["value"]
    pos = R("spectra06.positions")
    phi = position_phi_th()          # trap, in-core: Ch 10; reflector, pneumatic: Ch 6
    f = R("spectra06.f_ratio")
    y = ds2_year()
    yrs = R("ch24.service_years")
    m_al = nuc()["atomic_weight"]["Al"]["value"]
    r = Report()
    r.line("Lesson d-transmutation: silicon from Al-27(n,g)Al-28 -> Si-28")
    r.kv("sigma_0 (Atlas, 2200 m/s)", s0, ".3f", "b")
    r.kv("I_0 (Atlas)", i0, ".2f", "b")
    r.kv("hand: Si atom fraction per 1e22 (th)", model.transmuted_fraction(s0, 1e22), ".5f")
    r.kv("hand: Si wt % per 1e22 (th)", model.si_weight_percent(s0, 1e22, m_al, M_SI), ".4f", "%")
    r.kv("full-power days per year (DS-II)", y["fpd_per_year"], ".1f")
    rows = []
    for p, ph, ff in zip(pos, phi, f):
        rate = (s0 * ph + i0 * ph / ff) * 1e-24
        fl_th = ph * 86400 * y["fpd_per_year"] * yrs
        x = 1.0 - np.exp(-rate * 86400 * y["fpd_per_year"] * yrs)
        wt = 100.0 * x * M_SI / (x * M_SI + (1 - x) * m_al)
        rows.append([p, ph, ff, rate, fl_th, wt, (i0 / ff) / (s0 + i0 / ff)])
    r.line(f"{yrs} years at the CDR year, four teaching positions (Chapter 6)")
    r.table(["position", "phi_th", "f", "rate 1/s", "Phi 20 a", "Si wt %", "epi share"],
            rows, ["", ".2e", ".1f", ".3e", ".3e", ".4f", ".3f"])
    r.line("epi share: epithermal part of the capture rate / total rate")
    me = nuc()["mass_excess"]
    sn = me["Al-27"]["value"] + me["n"]["value"] - me["Al-28"]["value"]
    tr = (sn / 1e3) ** 2 / (2 * 28 * 931.494) * 1e6
    r.kv("S_n(Al-28) from AME2020", sn, ".2f", "keV")
    r.kv("one-photon capture recoil T_R", tr, ".0f", "eV")
    a_al = endf()["Al-27"]["AWR"] * 1.008665
    ed_al = R("materials24.displacement_energy_eV")["Al"]
    n_tr = float(model.nu_nrt(tr, 13, a_al, ed_al))
    r.kv("  N_NRT of that recoil", n_tr, ".1f")
    r.kv("  in-core capture-recoil dpa rate", rows[1][3] * n_tr, ".2e", "dpa/s")
    r.kv("saturation activity per g Al, trap", model.N_A / m_al * rows[0][3], ".3e", "Bq/g")
    hf = R("materials24.al6061_hfir_hfbr")
    r.kv("HFIR/HFBR data: thermal fluence", hf["thermal_fluence_n_cm2"], ".1e", "n/cm2")
    si_hf = model.si_weight_percent(s0, hf["thermal_fluence_n_cm2"], m_al, M_SI)
    r.kv("  its Si (wt %, 2200 m/s only)", si_hf, ".3f", "%")
    # years for the trap to reach the HFIR/HFBR silicon level (R1-M3)
    rate_t = (s0 * phi[0] + i0 * phi[0] / f[0]) * 1e-24
    x_hf = si_hf / 100 * m_al / (M_SI - si_hf / 100 * (M_SI - m_al))
    t_hf = -np.log(1.0 - x_hf) / rate_t / (86400 * y["fpd_per_year"])
    r.kv("  trap: years to that Si level", t_hf, ".1f", "a")
    r.kv("  trap Si at 20 a / that level", rows[0][5] / si_hf, ".3f")
    r.kv("  curves merge below (thermal)", hf["merge_below_thermal_n_cm2"], ".1e", "n/cm2")
    r.kv("  its Si (wt %)", model.si_weight_percent(s0, hf["merge_below_thermal_n_cm2"], m_al, M_SI), ".4f", "%")
    # plot: Si wt % vs years at the trap and in-core
    yy = np.linspace(0, 40, 81)
    rows = []
    for t in yy:
        vals = [t]
        for ph, ff in zip(phi[:3], f[:3]):
            rate = (s0 * ph + i0 * ph / ff) * 1e-24
            x = 1.0 - np.exp(-rate * 86400 * y["fpd_per_year"] * t)
            vals.append(100.0 * x * M_SI / (x * M_SI + (1 - x) * m_al))
        rows.append(vals)
    write_csv("diagrams/data/ch24-silicon.csv", ["years", "trap", "incore", "reflector"], rows)
    return r


def gases() -> Report:
    """H and He in aluminium from fast (n,p) and (n,alpha) (ENDF/B-VIII.0)."""
    nd = endf()["Al-27"]
    s = core_fast_spectrum("bol")
    eg = edges()
    y = ds2_year()
    r = Report()
    r.line("Lesson d-transmutation: H and He from Al-27(n,p) and (n,alpha)")
    phi01 = model.fraction_above(eg, s["total"], 1e5) * s["phi_g1"]
    for mt, gas in (("mt103", "H"), ("mt107", "He")):
        rate = float(np.sum(np.array(nd[mt + "_b"]) * s["total"]) * 1e-24)
        r.kv(f"{gas}: threshold ({mt})", nd[mt + "_threshold_eV"] / 1e6, ".3f", "MeV")
        r.kv(f"{gas}: rate per Al atom, core", rate, ".3e", "1/s")
        r.kv(f"{gas}: average sigma above 0.1 MeV", rate / phi01 * 1e27, ".3f", "mb")
        r.kv(f"{gas}: appm per CDR year", model.appm(rate, 86400 * y["fpd_per_year"]), ".2f")
    fa = R("materials24.al_gas_farrell")
    r.kv("Farrell: sigma(n,p), sigma(n,a) > 0.1 MeV", f"{fa['sigma_np_mb']} / {fa['sigma_na_mb']} mb")
    return r


if __name__ == "__main__":
    alloys().save("companion/ch24/expected/l_alloys.txt")
    silicon().save("companion/ch24/expected/l_silicon.txt")
    gases().save("companion/ch24/expected/l_gases.txt")
