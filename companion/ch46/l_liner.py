"""Lesson c: liner thermal mismatch, buckling strain and level-balance
resolution.  Output: expected/l_liner.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m


def run():
    L = c.LINER
    E_l, nu_l, a_l = L["E_GPa"] * 1e9, L["nu"], L["alpha_per_K"]
    t = L["thickness_mm"] * 1e-3
    dT = c.TEMPS["water_C"] - c.TEMPS["mean_construction_C"]
    rep = Report()
    rep.line("Lesson c: liner, warm-up from %.0f to %.0f degC (dT = %.0f K)" % (
        c.TEMPS["mean_construction_C"], c.TEMPS["water_C"], dT))
    rep.kv("liner free thermal strain a_l dT", a_l * dT, ".4e")
    rep.kv("concrete free thermal strain a_c dT", c.ALPHA * dT, ".4e")
    rep.kv("mismatch strain (a_l - a_c) dT", (a_l - c.ALPHA) * dT, ".4e")
    rep.kv("sigma if liner fully held (MPa)", m.liner_mismatch_stress(E_l, nu_l, a_l, c.ALPHA, dT) / 1e6, ".3f")
    rep.kv("sigma if no expansion allowed (MPa)", m.liner_free_biaxial(E_l, nu_l, a_l, dT) / 1e6, ".3f")
    rep.line("")
    rep.line("buckling of a strip between anchors, strain held in both directions:")
    rep.line("eps = pi^2/(3 (1+nu)) (t/b)^2")
    rep.line("anchor spacing b (mm)   eps_cr")
    for b in (150.0, 300.0, 600.0):
        eps = m.buckling_strain(t, b * 1e-3, nu_l)
        rep.line(f"{b:12.0f}   {eps:12.4e}")
    rep.line("")
    rep.line("sensitivity to dT: sigma, and anchor spacing b_cr where eps_mech = eps_cr")
    for f in (0.5, 1.0, 2.0):
        dT2 = dT * f
        s2 = m.liner_mismatch_stress(E_l, nu_l, a_l, c.ALPHA, dT2) / 1e6
        em = (a_l - c.ALPHA) * dT2
        bcr = m.buckling_spacing(t, em, nu_l)
        scr = math.pi ** 2 * E_l / (3 * (1 - nu_l ** 2)) * (t / bcr) ** 2 / 1e6
        rep.line(f"  dT {dT2:5.1f} K: sigma {s2:7.3f} MPa  eps_mech {em:.4e}  b_cr {bcr * 1e3:7.1f} mm")
        rep.line(f"      critical stress at that spacing {scr:7.3f} MPa (must equal sigma)")
    rep.kv("same with a 3 mm sheet, dT 18 K: b_cr (mm)",
           m.buckling_spacing(3e-3, (a_l - c.ALPHA) * dT, nu_l) * 1e3, ".1f")
    rep.line("")
    area = 2.0 * c.POOL["half_length_m"] * c.POOL["width_m"]
    rep.kv("pool surface area (m2)", area, ".1f")
    rep.line("level resolution 1 mm -> water volume (L), then time to see a leak q")
    dv = area * 1e-3 * 1e3
    rep.kv("volume per mm of level (L)", dv, ".1f")
    for q in (1.0, 10.0, 100.0):
        rep.line(f"  leak {q:6.1f} L/day: time to one resolution step {dv / q * 24:8.2f} h")
    rep.save("companion/ch46/expected/l_liner.txt")


if __name__ == "__main__":
    run()
