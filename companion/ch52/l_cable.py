"""Lesson e-cable: resistance, voltage drop and ampacity of a copper cable."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
cab = c.CAB
VL = c.GRID["V_lv_V"]
# [start: solve]
I = m.line_current(91.4e3, VL, 0.87)       # primary pump motor
R_km = m.cable_R_per_km(95.0, cab["T_op_C"])
dv = m.voltage_drop_pct(I, 0.08, R_km, cab["x_ohm_km"], 0.87, VL)
I_z = m.ampacity(95.0, cab["T_max_C"], cab["T_amb_C"], cab["R_th_Km_W"])
# [end: solve]
r.kv("load current", I, ".1f", "A")
r.kv("rho at 70 C", m.rho_cu(70.0), ".5f", "ohm mm2/m")
r.kv("R of 95 mm2 at 70 C", R_km, ".4f", "ohm/km")
r.kv("voltage drop over 80 m", dv, ".3f", "%")
r.kv("ampacity of 95 mm2 (thermal model)", I_z, ".1f", "A")
r.line()
rows = []
for S in (50.0, 70.0, 95.0, 120.0, 150.0, 185.0, 240.0):
    Rk = m.cable_R_per_km(S, cab["T_op_C"])
    rows.append([S, Rk, m.ampacity(S, cab["T_max_C"], cab["T_amb_C"], cab["R_th_Km_W"]),
                 m.voltage_drop_pct(I, 0.08, Rk, cab["x_ohm_km"], 0.87, VL)])
r.table(["mm2", "R ohm/km", "I_z A", "drop %"], rows, [".0f", ".4f", ".1f", ".3f"])
r.line()
r.kv("ampacity ratio 190/95 mm2 (sqrt law)", m.ampacity(190.0, 90, 30, 1.0) / I_z, ".4f")
r.kv("sqrt of area ratio", 2 ** 0.5, ".4f")
r.save(c.out("l_cable"))
