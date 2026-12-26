r"""Lessons f-dyn, f-drop, f-water, f-matrix (heavy loads: screening arithmetic only).
Raw strings only.  Run from the project root: python -X utf8 companion/ch56/l_crane.py"""
import math
import common as c
import model as m
from homayoun.report import Report

g = c.G
RP, WD, SC, LD = c.ROPE, c.WDROP, c.SCR, c.LOAD
dst = RP["stretch_mm"] * 1e-3

# ------------------------------------------------------------- f-dyn
r = Report()
r.line("Dynamic factor of a taut rope: three ways to take up the load (A-1114)")
# [start: dyn]
rows = []
for vm in RP["hoist_speed_m_min"]:
    vh = vm / 60.0
    rows.append([vm, vh * 1000.0, m.snatch_factor(vh, g, dst)])
f_slack = m.slack_factor(RP["slack_m"], dst)
f_sudden = m.slack_factor(0.0, dst)
# [end: dyn]
r.kv("static stretch under the load", RP["stretch_mm"], ".1f", "mm")
r.kv("natural angular frequency sqrt(g/delta)", math.sqrt(g / dst), ".3f", "1/s")
r.kv("speed scale sqrt(g delta)", math.sqrt(g * dst), ".4f", "m/s")
r.table(["hoist m/min", "hoist mm/s", "factor"], rows, [".1f", ".2f", ".4f"])
r.line()
r.kv("hoist speed that gives Chapter 44's 1.15", (c.CH44C["dyn_factor"] - 1.0) * math.sqrt(g * dst) * 60.0, ".3f", "m/min")
r.kv("Chapter 44 dynamic factor (hf.crane)", c.CH44C["dyn_factor"], ".2f")
r.kv("sudden application, no slack", f_sudden, ".3f")
r.kv("slack 0.05 m", f_slack, ".3f")
r.kv("stiffer rope, delta 2.5 mm, at 2 m/min", m.snatch_factor(2.0 / 60.0, g, 2.5e-3), ".4f")
r.kv("softer rope, delta 10 mm, at 2 m/min", m.snatch_factor(2.0 / 60.0, g, 10.0e-3), ".4f")
if __name__ == "__main__":
    r.save(c.out("l_dyn"))

# ------------------------------------------------------------- f-drop
r = Report()
r.line("Drop in air: speed and energy (A-1113, A-1116)")
masses = dict(zip(LD["names"], LD["mass_kg"]))
# [start: drop]
heights = SC["zone_h_m"]
E = {n: [m.drop_energy_kJ(mm, h, g) for h in heights]
     for n, mm in masses.items()}
# [end: drop]
r.table(["zone"] + list(masses), [[SC["zone_names"][i]] + [E[n][i] for n in masses] for i in range(len(heights))],
        ["s"] + [".1f"] * len(masses))
r.line()
for h in (1.0, 3.7, 7.5):
    r.kv(f"speed after a free fall of {h} m", math.sqrt(2 * g * h), ".3f", "m/s")
r.kv("energy of 9 t from 1 m / energy of 400 kg from 1 m", E["yoke"][0] / E["drum"][0], ".3f")
r.kv("mass ratio", masses["yoke"] / masses["drum"], ".3f")
r.kv("height that gives 5 kJ to the drum", SC["E_low_kJ"] * 1000 / (masses["drum"] * g), ".3f", "m")
r.kv("height that gives 5 kJ to the yoke", SC["E_low_kJ"] * 1000 / (masses["yoke"] * g), ".4f", "m")
r.kv("height that gives 100 kJ to the plug", SC["E_high_kJ"] * 1000 / (masses["plug"] * g), ".3f", "m")
r.kv("hook height limit (Chapter 44)", c.CH44C["hook_height_max_m"], ".1f", "m")
if __name__ == "__main__":
    r.save(c.out("l_drop"))

# ------------------------------------------------------------- f-water
r = Report()
r.line("Drop into the pool: quadratic drag (A-1115; depths from Chapter 22)")
M_ = c.CH44M
mass = masses["yoke"]
dims = (M_["yoke_l_m"], M_["yoke_w_m"], M_["yoke_h_m"])
Venv = dims[0] * dims[1] * dims[2]
A_flat = dims[0] * dims[1]
A_end = dims[1] * dims[2]
d_core = c.CH22["core_top_depth_m"]
d_floor = c.CH22["depth_m"]
# [start: water]
k_f, vt_f = m.water_params(mass, Venv, A_flat, WD["C_d"], WD["rho_w"], g)
k_e, vt_e = m.water_params(mass, Venv, A_end, WD["C_d"], WD["rho_w"], g)
rows = []
for h in WD["entry_heights_m"]:
    v0 = math.sqrt(2 * g * h)
    vf = m.speed_in_water(v0, k_f, vt_f, d_core)
    ve = m.speed_in_water(v0, k_e, vt_e, d_core)
    rows.append([h, v0, vf, 0.5 * mass * vf ** 2 / 1000.0, ve,
                 0.5 * mass * ve ** 2 / 1000.0])
# [end: water]
r.kv("yoke mass", mass, ".0f", "kg")
r.kv("envelope volume", Venv, ".3f", "m3")
r.kv("mean density of the envelope", mass / Venv, ".1f", "kg/m3")
r.kv("flat face area", A_flat, ".3f", "m2")
r.kv("end face area", A_end, ".3f", "m2")
r.kv("pool depth (Chapter 22 ch22.pool)", d_floor, ".1f", "m")
r.kv("core-top depth (same)", d_core, ".1f", "m")
r.kv("k, flat face", k_f, ".5f", "1/m")
r.kv("terminal speed, flat face", vt_f, ".3f", "m/s")
r.kv("k, end-on", k_e, ".5f", "1/m")
r.kv("terminal speed, end-on", vt_e, ".3f", "m/s")
r.kv("drag length 1/(2k), flat", 1.0 / (2 * k_f), ".3f", "m")
r.line()
r.table(["h m", "v0 m/s", "v flat", "E flat kJ", "v end", "E end kJ"], rows,
        [".1f", ".3f", ".3f", ".1f", ".3f", ".1f"])
r.line()
h0 = 5.0
v0 = math.sqrt(2 * g * h0)
g_eff = g * (1.0 - WD["rho_w"] * Venv / mass)
v_rk = m.speed_in_water_rk4(v0, k_f, vt_f, d_core, g_eff)
v_cf = m.speed_in_water(v0, k_f, vt_f, d_core)
r.kv("closed form, 5 m release, flat, at core top", v_cf, ".4f", "m/s")
r.kv("RK4 in depth (dz 1 mm)", v_rk, ".4f", "m/s")
r.kv("energy at core top, wet", 0.5 * mass * v_cf ** 2 / 1000.0, ".2f", "kJ")
r.kv("dry floor, same release height 5 m", m.drop_energy_kJ(mass, h0, g), ".2f", "kJ")
r.kv("potential energy released, 5 m plus 8.5 m", m.drop_energy_kJ(mass, h0 + d_core, g), ".2f", "kJ")
r.kv("share of that energy that arrives", 100 * 0.5 * mass * v_cf ** 2 / 1000.0 / m.drop_energy_kJ(mass, h0 + d_core, g), ".2f", "%")
r.kv("no-drag speed at core top", math.sqrt(2 * g * (h0 + d_core)), ".3f", "m/s")
r.kv("no-drag with buoyancy only", math.sqrt(v0 ** 2 + 2 * g_eff * d_core), ".3f", "m/s")
r.kv("g_eff / g", g_eff / g, ".4f")
if __name__ == "__main__":
    r.save(c.out("l_water"))

# ------------------------------------------------------------- f-matrix
r = Report()
r.line("Screening matrix: class of each load in each zone (placeholders A-1116)")
# [start: matrix]
zone_h = dict(zip(SC["zone_names"], SC["zone_h_m"]))
cls = {}
for n, mm in masses.items():
    for z, h in zone_h.items():
        cls[(n, z)] = m.classify(m.drop_energy_kJ(mm, h, g),
                                 SC["E_low_kJ"], SC["E_high_kJ"])
# [end: matrix]
hdr = ["zone"] + list(masses)
r.table(hdr, [[z] + [cls[(n, z)] for n in masses] for z in zone_h], ["s"] + ["s"] * len(masses))
r.line()
counts = {k: sum(1 for v in cls.values() if v == k) for k in "ABC"}
r.kv("cells in class A", counts["A"], "d")
r.kv("cells in class B", counts["B"], "d")
r.kv("cells in class C", counts["C"], "d")
Ew = 0.5 * masses["yoke"] * m.speed_in_water(math.sqrt(2 * g * zone_h["over_pool"]), k_f, vt_f, d_core) ** 2 / 1000.0
r.kv("yoke over the pool: dry energy at 3 m", E["yoke"][3], ".1f", "kJ")
r.kv("yoke over the pool: energy at core top", Ew, ".1f", "kJ")
r.kv("class of the dry value", cls[("yoke", "over_pool")])
r.kv("class of the wet value", m.classify(Ew, SC["E_low_kJ"], SC["E_high_kJ"]))
r.kv("cells that change class with a 2x lower E_high", sum(1 for (n, z), v in cls.items() if m.classify(m.drop_energy_kJ(masses[n], zone_h[z], g), SC["E_low_kJ"], SC["E_high_kJ"] / 2) != v), "d")
r.kv("cells that change class with a 2x higher E_low", sum(1 for (n, z), v in cls.items() if m.classify(m.drop_energy_kJ(masses[n], zone_h[z], g), SC["E_low_kJ"] * 2, SC["E_high_kJ"]) != v), "d")
if __name__ == "__main__":
    r.save(c.out("l_matrix"))
