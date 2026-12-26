"""Lesson f-diesel: generator size from the load list, motor-start dip."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
d = c.DSL
loads = c.all_loads()
# [start: solve]
P, Q, S = m.load_totals(loads, (1, 2, 3))
S_req_kW = P * d["margin"] / d["pf"]            # kVA from the kW need
S_req_kVA = S * d["margin"]                     # kVA from the vector sum
S_need = max(S_req_kW, S_req_kVA)
size = m.choose_size(S_need, d["sizes_kVA"])
S_start = m.motor_start_kVA(c.MOT["largest_motor_kW"], c.MOT["eta_motor"],
                            c.MOT["pf_motor"], c.MOT["lr_multiple"])
dip = m.dip_at_gen(S_start, size, d["Xd2_pu"])
# [end: solve]
r.kv("classes 1-3 demand P", P, ".1f", "kW")
r.kv("classes 1-3 demand S", S, ".1f", "kVA")
r.kv("kVA needed from kW (pf 0.8, +10 %)", S_req_kW, ".1f", "kVA")
r.kv("kVA needed from vector sum (+10 %)", S_req_kVA, ".1f", "kVA")
r.kv("chosen size", size, ".0f", "kVA")
r.kv("chosen size, active power", size * d["pf"], ".0f", "kW")
r.kv("loading, active power", P / (size * d["pf"]) * 100, ".1f", "%")
r.kv("start kVA of largest motor", S_start, ".1f", "kVA")
r.kv("generator short-circuit power", size / d["Xd2_pu"], ".0f", "kVA")
r.kv("voltage dip, no preload", dip * 100, ".2f", "%")
r.kv("dip if the next size down were used", m.dip_at_gen(S_start, 500.0, d["Xd2_pu"]) * 100, ".2f", "%")
r.line()
fuel = P * c.TML["fuel_h"] * d["sfc_L_per_kWh"]
r.kv("fuel for 24 h at classes 1-3 demand", fuel, ".0f", "L")
r.save(c.out("l_diesel"))
