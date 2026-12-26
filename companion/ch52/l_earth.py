"""Lesson e-earth: electrode resistance, ground potential rise, touch and step voltage; lightning."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
e, lg = c.EAR, c.LGT
rho = e["rho_soil_ohm_m"]
# [start: solve]
R_rod = m.rod_R(rho, e["rod_L_m"], e["rod_a_m"])
I_tt = e["V_phase"] / (R_rod + e["tt_R_B_ohm"])           # TT earth fault
V_frame = I_tt * R_rod
# equivalent hemisphere radius
r_eq = rho / (2 * math.pi * e["R_station_ohm"])
Vg, Vtouch, Vstep = m.touch_step(rho, e["ground_fault_A"], r_eq,
                                 e["d_touch_m"], e["step_m"])
# [end: solve]
r.kv("hemisphere of radius 1 m", m.hemisphere_R(rho, 1.0), ".2f", "ohm")
r.kv("rod resistance (L 3 m, a 8 mm)", R_rod, ".2f", "ohm")
r.kv("rod resistance, soil 400 ohm m", m.rod_R(400.0, 3.0, 0.008), ".2f", "ohm")
r.kv("TT earth-fault current", I_tt, ".2f", "A")
r.kv("voltage on the frame", V_frame, ".1f", "V")
r.line()
r.kv("station earth resistance", e["R_station_ohm"], ".2f", "ohm")
r.kv("equivalent hemisphere radius", r_eq, ".2f", "m")
r.kv("ground potential rise at 300 A", Vg, ".0f", "V")
r.kv("touch voltage, 20 m from centre", Vtouch, ".1f", "V")
r.kv("step voltage across 1 m at 20 m", Vstep, ".2f", "V")
r.kv("touch / GPR", Vtouch / Vg, ".4f")
r.line()
Vl = m.lightning_inductive_V(lg["I_peak_kA"], lg["rise_us"], lg["L_per_m_uH"],
                             lg["conductor_m"])
r.kv("inductive voltage, 10 m of conductor", Vl / 1e3, ".0f", "kV")
r.kv("resistive rise at the station earth", lg["I_peak_kA"] * e["R_station_ohm"], ".0f", "kV")
r.kv("resistive rise at one rod", lg["I_peak_kA"] * R_rod, ".0f", "kV")
r.save(c.out("l_earth"))
