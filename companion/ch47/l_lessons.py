"""Short numbers of the Chapter 47 lessons and of their self-tests: every number that a
lesson works out with a pencil and that no other program of the chapter prints."""
import math

import common as c
import model as m
from homayoun.report import Report

L, F, RF, G, PI = c.R("soil_layers"), c.R("footing"), c.R("rainfall"), c.R("groundwater"), c.R("pipes")
GW, r = m.GW, Report()
k = r.kv

r.line("c-bucket: ten litres of the sand (Gs 2.66, e 0.62)")
Gs, e = L["Gs"][1], L["e"][1]
n = e / (1 + e)
vs, vv = 10 * (1 - n), 10 * n
k("grains, pores", vs, ".2f", "L")
k("pores", vv, ".2f", "L")
ms = vs * Gs
k("dry", ms, ".1f", "kg")
k("half filled with water", ms + vv / 2, ".1f", "kg")
k("saturated", ms + vv, ".1f", "kg")
k("saturated, weighed under water", ms + vv - 10, ".1f", "kg")
for i, nm in enumerate(L["names"]):
    r.line(f"  {nm:<7} moist {m.layer_gamma(L, i, False):6.2f}  saturated {m.layer_gamma(L, i, True):6.2f}  under water {m.layer_gamma(L, i, True) - GW:6.2f}")
k("self-test 2: e = 0.50, saturated", (2.66 + 0.5) / 1.5 * GW, ".2f", "kN/m3")
r.line()
r.line("c-profile and d-eff")
for z in (2.0, 5.0, 8.0, 11.0):
    s, u, se = m.stress_profile(L, z, 2.0)
    s0, u0, se0 = m.stress_profile(L, z, 0.0)
    s6, u6, se6 = m.stress_profile(L, z, 6.0)
    for zw, q in ((2, (s, u, se)), (0, (s0, u0, se0)), (6, (s6, u6, se6))):
        r.line(f"  z {z:4.1f}  table {zw} m: total {q[0]:6.1f}  water {q[1]:6.1f}  grains {q[2]:6.1f}")
k("loss of grain stress per metre of rise in the sand", GW - (m.layer_gamma(L, 1, True) - m.layer_gamma(L, 1, False)), ".2f", "kPa")
k("the same in the fill", GW - (m.layer_gamma(L, 0, True) - m.layer_gamma(L, 0, False)), ".2f", "kPa")
k("grain stress at 11 m after the rise to the ground, share", m.stress_profile(L, 11.0, 0.0)[2] / m.stress_profile(L, 11.0, 2.0)[2], ".3f")
r.line()
r.line("d-mc: heap and wall")
k("heap 2 m wide, 0.67 m high: angle", math.degrees(math.atan(0.67)), ".1f", "deg")
g, gb = m.layer_gamma(L, 1, False), m.layer_gamma(L, 1, True) - GW
Ka = m.ka(34.0)
k("Ka(34)", Ka, ".3f")
k("moist sand, 5 m wall", 0.5 * Ka * g * 25, ".1f", "kN/m")
k("grains, water at the top", 0.5 * Ka * gb * 25, ".1f", "kN/m")
k("water, water at the top", 0.5 * GW * 25, ".1f", "kN/m")
k("sum", 0.5 * Ka * gb * 25 + 0.5 * GW * 25, ".1f", "kN/m")
k("ratio", (0.5 * Ka * gb * 25 + 0.5 * GW * 25) / (0.5 * Ka * g * 25), ".2f")
k("shear strength at 100 and 200 kPa", 100 * math.tan(math.radians(34)), ".1f", "kPa")
r.line()
r.line("e-terz: self-tests")
g1 = m.layer_gamma(L, 0, False)
Ng = c.hand(47)["bearing.Ngamma_phi30_upper_bound"]["value"]
Nq = m.nq_prandtl(30.0)
for B, D in ((2.0, 1.0), (3.0, 1.0), (2.0, 2.0)):
    ge = m.gamma_eff_water(g1, m.layer_gamma(L, 0, True), 2.0 - D, B)
    r.line(f"  B {B:.0f} D {D:.0f}: gamma_eff {ge:6.2f}  surcharge {g1 * D * Nq:6.1f}  weight {0.5 * ge * B * Ng:6.1f}  qu {g1 * D * Nq + 0.5 * ge * B * Ng:6.1f}")
k("clay at once: 5.14 cu", (math.pi + 2) * 40, ".0f", "kPa")
k("the same clay after years, c 5, phi 24", 5 * (m.nq_prandtl(24) - 1) / math.tan(math.radians(24)) + g1 * m.nq_prandtl(24), ".0f", "kPa")
k("0.5 kPa of cohesion at 30 deg", 0.5 * (Nq - 1) / math.tan(math.radians(30)), ".1f", "kPa")
t34 = math.tan(math.radians(34))
k("strength at 6 m, table 2 m", m.stress_profile(L, 6.0, 2.0)[2] * t34, ".1f", "kPa")
k("strength at 6 m, table at the ground", m.stress_profile(L, 6.0, 0.0)[2] * t34, ".1f", "kPa")
r.line()
r.line("f-cons, f-time")
k("lab sample 20 mm, two faces: t90", m.tv_for_u(0.9) * 0.01 ** 2 / 2.5 * 365.25 * 24 * 60, ".1f", "min")
k("ratio of the drainage paths squared", (3.0 / 0.01) ** 2, ".0f")
k("clay 6 m, change of e", 0.30 * math.log10((119.629 + 55.956) / 119.629), ".4f")
k("half the load", 1000 * m.consolidation_settlement(0.3, 1.05, 6, 119.629, 55.956 / 2), ".0f", "mm")
M0 = 2.05 * 119.629 * math.log(10) / 0.30
k("modulus of the clay at the stress of today, (1+e0) s0 ln10/Cc", M0, ".0f", "kPa")
k("cv = k M / gamma_w from the table of permeabilities", G["k_clay_m_s"] * M0 / GW * 365.25 * 86400, ".2f", "m2/a")
for Tv in (0.197, 0.477, 0.556, 0.848):
    r.line(f"  Tv {Tv:5.3f}: sqrt(4Tv/pi) {math.sqrt(4 * Tv / math.pi):.3f}   1 - 8/pi2 exp(-pi2 Tv/4) {1 - 8 / math.pi ** 2 * math.exp(-math.pi ** 2 * Tv / 4):.3f}")
k("excess pressure left in the middle when U = 0.5", sum(4 / math.pi * (-1) ** j / (2 * j + 1) * math.exp(-(2 * j + 1) ** 2 * math.pi ** 2 * 0.1967 / 4) for j in range(4)), ".3f")
k("t90 with cv one fifth", 5 * 0.848 * 9 / 2.5, ".1f", "a")
k("5 m of sand, one way out: t90", 0.848 * 25 / (1e-4 * 33654 / GW), ".0f", "s")
k("layer 3 m, two faces, t90", 0.848 * 1.5 ** 2 / 2.5, ".2f", "yr")
r.line()
r.line("g-seep")
k("flow through 1 m2 of sand at i = 0.1, per day", 1e-4 * 0.1 * 86400, ".3f", "m3")
k("the same through clay", G["k_clay_m_s"] * 0.1 * 86400 * 1e6, ".2f", "mL")
k("critical gradient of the fill", (2.65 - 1) / 1.7, ".3f")
r.line()
r.line("g-uplift self-tests")
A = 71.69
for zw in (3.0, 1.5):
    k("W/U, table %.1f m" % zw, 3119.2 / (GW * (5.3 - zw) * A), ".3f")
Wt = 2498.7 + 24 * 0.3 * 60
k("base slab 0.30 m thicker inside: weight", Wt + 620.5, ".0f", "kN")
k("  W/U with the table at 0.60 m", (Wt + 620.5) / (GW * 4.7 * A), ".3f")
k("ground at 7.0 m, river flood level: W/U", 3119.2 / (GW * (5.3 - 0.572) * A), ".3f")
k("uplift at 0.68 m minus the weight", GW * 4.62 * A - 3119.2, ".0f", "kN")
k("displaced volume, table at 2 m", 3.3 * A, ".0f", "m3")
k("slope of the water at the edge of the pit", 3.25e-3 / (1e-4 * 2 * math.pi * 11.06 * 3), ".2f")
r.line()
r.line("h-rain, h-pipe")
r.line("  areas, ha: " + ", ".join(f"{4.2093 * a:.2f} (C {q})" for a, q in zip(RF["area_share"], RF["runoff_C"])))
k("yard 1800 m2, night", 0.9 * 1800 * 10.562 / 1000, ".1f", "m3/h")
for d in PI["diameters_mm"]:
    q = m.manning_full_Q(d / 1000, PI["manning_n"], PI["slope"])
    r.line(f"  D {d:4d} mm  full flow {q:6.3f} m3/s")
k("one hour intensity: Q", m.rational_Q(0.609, 45.454, 4.2093), ".3f", "m3/s")
i10 = m.idf(1100, 10, .75, 10)
k("roof 2000 m2, 10 min", m.rational_Q(.95, i10, .2) * 1000, ".1f", "L/s")
r.line()
r.line("h-store: triangle, 26.17 L/s, 40 min")
Qp, tb = 26.17, 2400.0
k("HEC-22 eq. 10.4 with Qo = 10", 0.5 * tb * (Qp - 10) / 1000, ".1f", "m3")
k("ours with Qo = 10 from the start", 0.5 * tb * (Qp - 10) ** 2 / Qp / 1000, ".2f", "m3")
k("HEC-22 with the orifice peak 5.71", 0.5 * tb * (Qp - 5.714) / 1000, ".1f", "m3")
k("ours with the orifice peak 5.71 constant", 0.5 * tb * (Qp - 5.714) ** 2 / Qp / 1000, ".1f", "m3")
k("Qo = 13", 0.5 * tb * (Qp - 13) ** 2 / Qp / 1000, ".2f", "m3")
r.line()
r.line("h-seg, j-fire, j-gate self-tests")
th = c.half_life_s("F-18") / 3600
k("spill 200 MBq in 31.59 m3: hold", th * math.log2(200e6 / 31.59 / 1e4), ".1f", "h")
k("the same in 999.8 m3", th * math.log2(200e6 / 999.78 / 1e4), ".1f", "h")
v = m.retention_volume(3000, 60, m.idf(1100, 10, .75, 60), 1500, .9, 6, .2)
k("fire of 60 min: sum, with margin", v["sum"], ".1f", "m3")
k("  with margin", v["design"], ".1f", "m3")
for b in (0.0, 0.05, 0.1, 0.2):
    r.line(f"  beta {b:4.2f}: {m.p_both_fail(.01, .02, b) * 1e4:5.1f} in 10000 demands")
k("three equal valves 0.01, beta 0.1, independent part ignored", 0.1 * 0.01, ".1e")
k("flow into the ring in the night", 0.9 * 1800 * 10.562 / 1000, ".1f", "m3/h")
k("mixed tank, ratio 5000, 3 m3/h", 4999 * th / math.log(2) * 3, ".0f", "m3")
k("5000 with the spill of the yard", 2000e6 / 31.59 / 1e4, ".0f")
r.save(c.out("l_lessons"))
