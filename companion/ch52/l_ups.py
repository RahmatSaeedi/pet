"""Lesson f-ups: which loads are on the UPS, its kVA rating, efficiency curve."""
import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
u = c.UPS
byid = {L["id"]: L for L in c.all_loads()}
ups_ids = ["it_comms", "cyc_control", "scanner"]
# [start: solve]
P = sum(byid[i]["P_kW"] * byid[i]["df"] for i in ups_ids)
S_avg = sum(byid[i]["P_kW"] * byid[i]["df"] / byid[i]["pf"] for i in ups_ids)
scn = byid["scanner"]
S_pk = S_avg - scn["P_kW"] * scn["df"] / scn["pf"] + c.SCN["S_peak_kVA"]
size = m.choose_size(S_pk, u["sizes_kVA"])
# [end: solve]
r.kv("UPS average load P", P, ".2f", "kW")
r.kv("UPS average load S", S_avg, ".2f", "kVA")
r.kv("peak S (scanner pulse added)", S_pk, ".2f", "kVA")
r.kv("smallest listed size covering the peak", size, ".0f", "kVA")
r.kv("size if chosen from the average only", m.choose_size(S_avg, u["sizes_kVA"]), ".0f", "kVA")
r.kv("average load as fraction of chosen size", S_avg / size * 100, ".1f", "%")
r.line()
rows = []
for x in (0.10, 0.25, 0.5, 0.75, 1.0):
    e = m.ups_efficiency(x, u["p0_frac"], u["a_loss"], u["k_loss"])
    rows.append([x, e * 100])
r.table(["load fraction", "efficiency %"], rows, [".2f", ".2f"])
x_av = P / (size * u["pf_out"])
r.kv("operating fraction (active power)", x_av, ".3f")
r.kv("efficiency there", m.ups_efficiency(x_av, u["p0_frac"], u["a_loss"], u["k_loss"]) * 100, ".2f", "%")
x_opt = (u["p0_frac"] / u["k_loss"]) ** 0.5
r.kv("fraction of best efficiency sqrt(p0/k)", x_opt, ".3f")
r.kv("best efficiency", m.ups_efficiency(x_opt, u["p0_frac"], u["a_loss"], u["k_loss"]) * 100, ".2f", "%")
r.save(c.out("l_ups"))
