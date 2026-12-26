"""Chapter 20, lesson group g and WE 20-3: plate bending, Miller's critical
velocity, its variants, margin and sensitivity.

    python companion/ch20/lessons_g.py
"""
from __future__ import annotations

import common as c
from common import model as m
from homayoun.report import Report, write_csv

OUT = "companion/ch20/expected/"
AL = c.reg("hyd20.al6061")
E, NU = AL["E_GPa"] * 1e9, AL["nu"]
MIL = c.reg("hyd20.miller")
B = c.WIDTH                     # span between the side plates (clamped edges)


def beam():
    r = Report()
    d_h = m.flexural_rigidity(E, c.T_PLATE, NU)
    d_s = E * (c.T_PLATE ** 3 - c.T_MEAT ** 3) / (12 * (1 - NU ** 2))
    d_c = 2 * m.flexural_rigidity(E, c.T_CLAD, NU)
    q = 1000.0
    r.line("Lesson g-beam: wide plate, clamped on the side plates, q = 1 kPa")
    r.kv("E (GPa), nu", f"{E/1e9:.1f}  {NU:.2f}")
    r.kv("span b (mm), thickness a (mm)", f"{B*1e3:.1f}  {c.T_PLATE*1e3:.2f}")
    r.kv("D homogeneous E a^3/12(1-nu^2) (N m)", d_h, ".4f")
    r.kv("D sandwich, clad only (a^3 - am^3)", d_s, ".4f")
    r.kv("D two free clad sheets 2 ac^3", d_c, ".4f")
    r.kv("w_max = q b^4/(384 D) (um)", m.clamped_wmax(q, B, d_h) * 1e6, ".3f")
    r.kv("w_mean = q b^4/(720 D) (um)", m.clamped_wmean(q, B, d_h) * 1e6, ".3f")
    r.kv("w_mean simply supported (um)", m.simply_wmean(q, B, d_h) * 1e6, ".3f")
    r.kv("ratio w_mean/w_max (clamped)", 384 / 720, ".4f")
    r.save(OUT + "l_beam.txt")
    rows = [[x / 50.0, m.clamped_deflection(B * x / 50.0, q, B, d_h)
             / m.clamped_wmax(q, B, d_h)] for x in range(51)]
    write_csv("diagrams/data/ch20-beam.csv", ["x", "w"], rows)
    return d_h


def miller():
    base = c.core()
    w = base["w"]
    rho = w["rho"]
    v_s = base["std"].channels[0].velocity(base["dpc_std"], rho, w["mu"])
    v_o = base["std"].channels[1].velocity(base["dpc_std"], rho, w["mu"])
    d_h = m.flexural_rigidity(E, c.T_PLATE, NU)
    # [start: miller]
    a, h = c.T_PLATE, c.GAP
    vc = m.miller_velocity(E, a, h, B, rho, NU, MIL["coef_clamped"])
    vc_ss = m.miller_velocity(E, a, h, B, rho, NU, MIL["coef_simple"])
    k_cl = MIL["coef_clad_only"]               # two free clad sheets
    vc_cl = m.miller_velocity(E, c.T_CLAD, h, B, rho, NU, k_cl)
    a_eff = (c.T_PLATE ** 3 - c.T_MEAT ** 3) ** (1 / 3)
    vc_sw = m.miller_velocity(E, a_eff, c.GAP, B, rho, NU, MIL["coef_clamped"])
    k_plate = 720.0 * d_h / B ** 4             # Pa per m of mean deflection
    k_fluid = 4.0 * rho * v_s ** 2 / c.GAP     # Pa per m, both walls moving
    # [end: miller]
    r = Report()
    r.line("WE 20-3: Miller critical velocity of the HRR plates")
    r.kv("water rho (kg/m3) at T (C)", f"{rho:.2f} at {w['T']:.2f}")
    r.kv("channel velocity std inner (m/s)", v_s, ".4f")
    r.kv("Vc clamped, homogeneous (m/s)", vc, ".3f")
    r.kv("Vc simply supported (m/s)", vc_ss, ".3f")
    r.kv("Vc clad only, 30 ac^3 (m/s)", vc_cl, ".3f")
    r.kv("Vc sandwich a^3 - am^3 (m/s)", vc_sw, ".3f")
    r.kv("ratio Vc / v (clamped)", vc / v_s, ".3f")
    r.kv("ratio v / Vc", v_s / vc, ".4f")
    r.kv("outer channel v / Vc", v_o / vc, ".4f")
    r.kv("(v/Vc)^2 = k_fluid / k_plate", (v_s / vc) ** 2, ".5f")
    r.kv("k_plate 720 D/b^4 (MPa/m)", k_plate / 1e6, ".3f")
    r.kv("k_fluid 4 rho v^2/h (MPa/m)", k_fluid / 1e6, ".4f")
    r.kv("amplification 1/(1-(v/Vc)^2)", 1 / (1 - (v_s / vc) ** 2), ".4f")
    r.kv("2/3 of Vc (published practice)", vc * float(c.reg("hyd20.design_fraction")), ".3f")
    r.save(OUT + "we3_miller.txt")
    r = Report()
    r.line("Sensitivity: Vc ~ a^1.5 h^0.5 b^-2 E^0.5")
    for lab, fac in (("a -3 %", 0.97 ** 1.5), ("h -4.5 %", (2.13 / 2.23) ** 0.5),
                     ("b +1 mm", (B / (B + 1e-3)) ** 2),
                     ("E 73.06 GPa", (73.06e9 / E) ** 0.5),
                     ("water 20 C", (rho / c.water(20.0)["rho"]) ** 0.5)):
        r.kv(f"  {lab}: Vc (m/s)", vc * fac, ".3f")
    # ANL family check (TECDOC-233 Eq. 11 without the 2/3)
    a = c.reg("hyd20.anl_th_10mw")
    ea = a["E_bar"] * 1e5
    aa = (c.T_PLATE ** 3 - c.T_MEAT ** 3) ** (1 / 3)
    vc_a = m.miller_velocity(ea, aa, a["channel_mm"] * 1e-3,
                             a["channel_width_cm"] * 1e-2, a["rho"], a["nu"])
    r.save(OUT + "we3_sens.txt")
    r = Report()
    r.kv("ANL inputs: Vc (m/s)", vc_a, ".3f")
    r.kv("ANL inputs: Vc / 2.97 m/s", vc_a / a["v_ms"], ".3f")
    r.kv("ANL inputs: 2/3 Vc (m/s)", 2 / 3 * vc_a, ".3f")
    r.save(OUT + "we3_anl.txt")
    r = Report()
    ho = c.reg("hyd20.ho2004")
    vc_ho = m.miller_velocity(ho["E_GPa"] * 1e9, ho["plate_mm"][2] * 1e-3,
                              ho["channel_mm"] * 1e-3, ho["channel_width_mm"] * 1e-3,
                              ho["rho_water"], ho["nu"])
    r.kv("Ho 2004 rebuilt Vc (m/s), published", f"{vc_ho:.2f}  {ho['miller_ms']:.1f}")
    r.kv("Ho 2004 collapse / Vc", ho["collapse_ms"][0] / ho["miller_ms"], ".3f")
    an = c.reg("hyd20.andrade2022")
    r.kv("Andrade 2022 instability / Vc", an["instability_ms"] / an["miller_ms"], ".3f")
    et = c.reg("hyd20.etr_collapse")
    r.kv("ETR observed / calculated", et["observed_fts"] / et["calc_fts"], ".3f")
    r.save(OUT + "we3_exp.txt")
    rows = [[x / 100.0, 1.0 / (1.0 - (x / 100.0) ** 2)] for x in range(0, 96)]
    write_csv("diagrams/data/ch20-amplify.csv", ["r", "a"], rows)
    return vc, v_s


if __name__ == "__main__":
    beam()
    miller()
