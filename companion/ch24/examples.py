"""Chapter 24 worked examples written by the writer: WE 24-1 (oxide over a
cycle), WE 24-2 (dpa in Al), WE 24-5 (silicon), WE 24-6 (swelling),
WE 24-8 (concrete behind a beam-tube gap). WE 24-3, 24-4, 24-7 are in
examples_gh.py.

    python companion/ch24/examples.py
"""
from __future__ import annotations

import math

import numpy as np

from common import R, Report, model, edges, core_fast_spectrum, ds2_year, endf, nuc, owner_handover, position_phi_th
import lessons_e as le
import lessons_f as lf
import lessons_i as li

K0 = 273.15


def we1() -> Report:
    _, out = le.griess_hrr()
    s = out["state"]
    g = R("materials24.griess")
    k_ox = out["k_ox"]
    y = ds2_year()
    cyc_h = out["cyc_h"]
    n_cyc = y["discharge_pct"] / y["step_pct"]
    r = Report()
    r.line("WE 24-1: oxide over one hot cycle and over the fuel life (Griess)")
    r.kv("hot-spot T_s (final, Ch 21 wall maximum)", s["ts_hot"], ".2f", "C")
    r.kv("hot-spot q''", s["q_hot"] / 1e4, ".2f", "W/cm2")
    r.kv("one hot cycle at power", cyc_h, ".1f", "h")
    rows = []
    for n in (1, 2, 4, 8, 12):
        x = model.griess_thickness_um(n * cyc_h, s["ts_hot"] + K0, g["a_mil"][1], g["p"], g["b_K"])
        x5 = model.griess_thickness_um(n * cyc_h, s["ts_hot"] + K0, g["a_mil"][0], g["p"], g["b_K"])
        rows.append([n, x, model.oxide_dt(s["q_hot"] / 1e4, x, k_ox), x5,
                     model.oxide_dt(s["q_hot"] / 1e4, x5, k_ox)])
    r.table(["cycles", "x pH 6 um", "dT K", "x pH 5 um", "dT K"], rows,
            ["d", ".2f", ".2f", ".2f", ".2f"])
    r.kv("cycles to discharge", n_cyc, ".2f")
    x1 = model.griess_thickness_um(cyc_h, s["ts_hot"] + K0, g["a_mil"][1], g["p"], g["b_K"])
    for d in (-5.0, 5.0):
        xd = model.griess_thickness_um(cyc_h, s["ts_hot"] + d + K0, g["a_mil"][1], g["p"], g["b_K"])
        r.kv(f"sensitivity: T_s {d:+.0f} K, ratio", xd / x1, ".3f")
    xm = model.griess_thickness_um(cyc_h, s["ts_mean"] + K0, g["a_mil"][1], g["p"], g["b_K"])
    r.kv("mean plate, one cycle", xm, ".2f", "um")
    r.kv("mean plate dT", model.oxide_dt(s["q_mean"] / 1e4, xm, k_ox), ".3f", "K")
    pw = R("materials24.pawel")
    xp = model.pawel_thickness_um(cyc_h, s["tb_hot"] + K0, s["q_hot"] / 1e6, 0.0, pw["n"],
                                  pw["k0"], pw["b_K"], pw["flux_coeff_K_per_MW_m2"])
    r.kv("Pawel, hot spot, one cycle", xp, ".3f", "um")
    xmix = model.griess_thickness_um(n_cyc * cyc_h, s["ts_mixed"] + K0, g["a_mil"][1], g["p"], g["b_K"])
    r.kv("mixed method T_s (D-913c)", s["ts_mixed"], ".2f", "C")
    r.kv("mixed method, Griess at discharge", xmix, ".2f", "um")
    r.kv("  its oxide drop", model.oxide_dt(s["q_hot"] / 1e4, xmix, k_ox), ".2f", "K")
    return r


def we2() -> Report:
    s = core_fast_spectrum("bol")
    eg = edges()
    y = ds2_year()
    nd = endf()["Al-27"]
    ed = R("materials24.displacement_energy_eV")
    a_m = nd["AWR"] * 1.008665
    d = model.dpa_xs(nd, eg, 13, a_m, ed["Al"])
    rate = model.dpa_rate(d["total"], s["total"])
    phi01 = model.fraction_above(eg, s["total"], 1e5) * s["phi_g1"]
    per = rate / phi01
    cyc_s = y["fpd_per_cycle"] * 86400.0
    res_s = y["discharge_pct"] / y["step_pct"] * cyc_s
    fr = R("hrr.hcf_radial_local")
    r = Report()
    r.line("WE 24-2: dpa in aluminium from the fast fluence")
    r.kv("phi(E > 0.1 MeV), core average", phi01, ".4e", "n/(cm2 s)")
    r.kv("dpa per n/cm2 (E > 0.1 MeV)", per, ".4e")
    r.kv("fast fluence per hot cycle", phi01 * cyc_s, ".4e", "n/cm2")
    r.kv("dpa per hot cycle", rate * cyc_s, ".4f")
    r.kv("dpa over the fuel residence", rate * res_s, ".3f")
    r.kv("hottest plate (x F_R = 1.4)", rate * res_s * fr, ".3f")
    yrs = R("ch24.service_years")
    r.kv(f"structure at 0.1 x flux, {yrs} a", rate * 0.1 * yrs * y["fpd_per_year"] * 86400, ".3f")
    # sensitivities
    d27 = model.dpa_xs(nd, eg, 13, a_m, 27.0)
    r.kv("E_d 27 eV instead of 25: ratio", model.dpa_rate(d27["total"], s["total"]) / rate, ".4f")
    di = model.dpa_xs(nd, eg, 13, a_m, ed["Al"], anisotropic=False)
    r.kv("isotropic scattering: ratio", model.dpa_rate(di["total"], s["total"]) / rate, ".4f")
    ch = model.chi_bins(eg, *_pfns())
    allfis = s["phi_g1"] * ch / ch.sum()
    r.kv("all of group 1 fission-shaped: ratio", model.dpa_rate(d["total"], allfis) / rate, ".4f")
    return r


def _pfns():
    p = nuc()["neutron_xs"]["fission"]["U-235"]["pfns_thermal"]
    return np.array(p["E_eV"], float), np.array(p["chi_per_eV"], float)


def we5() -> Report:
    al = nuc()["neutron_xs"]["nuclides"]["Al-27"]
    s0, i0 = al["sigma_g"]["value"], al["I_g"]["value"]
    y = ds2_year()
    m_al = nuc()["atomic_weight"]["Al"]["value"]
    m_si = 28.0855
    hf = R("materials24.al6061_hfir_hfbr")
    target_wt = model.si_weight_percent(s0, hf["thermal_fluence_n_cm2"], m_al, m_si)
    r = Report()
    r.line("WE 24-5: years to the HFIR/HFBR silicon level at three positions")
    r.kv("Si at 1e23 thermal (HFIR/HFBR level)", target_wt, ".3f", "wt %")
    rows = []
    for p, ph, ff in zip(R("spectra06.positions")[:3], position_phi_th()[:3],
                         R("spectra06.f_ratio")[:3]):
        rate = (s0 * ph + i0 * ph / ff) * 1e-24
        out = [p]
        for wt in (0.02, 1.0, target_wt):
            x = wt * m_al / (m_si * 100 - wt * (m_si - m_al))   # atom fraction for wt %
            t = -math.log(1 - x) / rate / (y["fpd_per_year"] * 86400)
            out.append(t)
        rows.append(out)
    r.table(["position", "a to 0.02 %", "a to 1 %", "a to HFIR"], rows,
            ["", ".2f", ".1f", ".1f"])
    r.line("years at the CDR year (301.4 FPD); Hogdahl rate, Chapter 6 positions")
    return r


def we6() -> Report:
    _, f = lf.fission()
    ps = R("materials24.particle_swelling")["U3Si2"] / 100.0
    fr = R("hrr.hcf_radial_local")
    fz = owner_handover(19)["F_z_cosine"]   # Ch 19 chopped cosine, H_e = 76 cm
    gap = R("hrr.water_channel") * 1e3
    r = Report()
    r.line("WE 24-6: meat swelling and channel narrowing at discharge")
    rows = []
    for name, fac in (("element average", 1.0), ("hot element x F_R", fr),
                      ("hot spot x F_R x F_z", fr * fz)):
        dv = ps * f["fd"] * fac / 1e21
        dt = dv * 510.0
        rows.append([name, f["fd"] * fac, dv * 100, dt, dt / gap * 100])
    r.table(["where", "F 1/cm3", "dV/V %", "dt um", "gap %"], rows,
            ["", ".3e", ".2f", ".1f", ".2f"])
    r.kv("axial peak/average used (cosine)", fz, ".4f")
    r.line("upper bound: no swelling taken up by the as-made porosity")
    return r


def we8() -> Report:
    s = core_fast_spectrum("bol")
    phi0 = model.fraction_above(edges(), s["total"], 1e5) * s["phi_g1"]
    sr = li.water_removal()
    y = ds2_year()
    yrs = R("ch24.concrete_years")
    t_s = yrs * y["fpd_per_year"] * 86400.0
    lim = R("materials24.concrete_field")["fluence_n_cm2"]
    dec = R("materials24.concrete_attenuation")
    dmid = sum(dec) / 2.0
    r = Report()
    r.line("WE 24-8: concrete behind a 50 cm water gap (beam-tube region)")
    x = R("ch24.water_to_wall_cm")[0]
    f_surf = model.attenuated(phi0, x, 1 / sr) * t_s
    r.kv("water between core edge and wall", x, ".0f", "cm")
    r.kv(f"fluence at the concrete face, {yrs} a", f_surf, ".3e", "n/cm2")
    r.kv("decades above 1e19", math.log10(f_surf / lim), ".3f")
    for dd in (dec[0], dmid, dec[1]):
        r.kv(f"depth below 1e19, {dd:.1f} cm/decade", math.log10(f_surf / lim) * dd, ".1f", "cm")
    r.kv("fluence at 30 cm depth (13.5 cm/dec)", f_surf * 10 ** (-30 / dmid), ".3e", "n/cm2")
    # sensitivity to the edge flux (edge = half of the core average)
    r.kv("depth if the edge flux is half", math.log10(f_surf / 2 / lim) * dmid, ".1f", "cm")
    # Chapter 33's removal cross section of ordinary concrete, read by name
    key = "removal.concrete.sigma_R.H_0.022wt"
    sr_c = owner_handover(33)[key]["value"]
    r.kv("Ch 33 Sigma_R, NIST concrete (H 0.022 wt)", sr_c, ".4f", "1/cm")
    r.kv("  cm per decade, ln10 / Sigma_R", math.log(10) / sr_c, ".1f", "cm")
    r.kv("  depth below 1e19 with it", math.log10(f_surf / lim) * math.log(10) / sr_c, ".1f", "cm")
    return r


if __name__ == "__main__":
    we1().save("companion/ch24/expected/we1_oxide.txt")
    we2().save("companion/ch24/expected/we2_dpa.txt")
    we5().save("companion/ch24/expected/we5_silicon.txt")
    we6().save("companion/ch24/expected/we6_swelling.txt")
    we8().save("companion/ch24/expected/we8_concrete.txt")
