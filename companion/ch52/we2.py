"""WE 52-2 (D): battery capacity for a 48 V bus over a stepped duty cycle."""
import common as c
import model as m
from homayoun.report import Report

W = c.R("we_inputs")["we2"]
b = c.BAT
r = Report()
# [start: solve]
V_end = W["cells"] * b["V_cell_end"]
duty = [(W["momentary_W"] / V_end, W["momentary_s"] / 3600.0)]
for p, h in zip(W["duty_W"], W["duty_h"]):
    duty.append((p / V_end, h))
Cmax, parts = m.sections_capacity(duty, b["H_rate_h"], b["peukert_k"])
C_des = m.battery_design(Cmax, b["aging"], b["temp_factor"], b["margin"])
# [end: solve]
r.kv("end-of-discharge voltage", V_end, ".1f", "V")
for (I, h), p in zip(duty, parts):
    r.line(f"  step current {I:7.2f} A for {h:7.4f} h  ->  section capacity {p:7.2f} Ah")
r.kv("largest section", Cmax, ".2f", "Ah")
r.kv("design capacity (x 1.25 x 1.10)", C_des, ".2f", "Ah")
r.kv("sum of I x t (no Peukert)", sum(I * h for I, h in duty), ".2f", "Ah")
r.save(c.out("we2"))
