"""Lesson e-load and e-class: the campus load list, totals by class."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
loads = c.all_loads()
# [start: solve]
rows = []
for cls in (1, 2, 3, 4):
    P, Q, S = m.load_totals(loads, (cls,))
    conn = sum(L["P_kW"] for L in loads if L["cls"] == cls)
    rows.append([cls, conn, P, Q, S, P / S])
P, Q, S = m.load_totals(loads)
# [end: solve]
r.table(["class", "conn kW", "P kW", "Q kvar", "S kVA", "pf"], rows,
        [".0f", ".1f", ".1f", ".1f", ".1f", ".3f"])
r.kv("all loads: demand P", P, ".1f", "kW")
r.kv("all loads: demand Q", Q, ".1f", "kvar")
r.kv("all loads: demand S", S, ".1f", "kVA")
r.kv("all loads: pf", P / S, ".4f")
r.kv("sum of kVA of each load (WRONG)", sum(
    L["P_kW"] * L["df"] / L["pf"] for L in loads), ".1f", "kVA")
r.kv("connected kW (no demand factor)", sum(L["P_kW"] for L in loads), ".1f", "kW")
r.line()
r.line("the two loads taken from other chapters")
for L in loads[-2:]:
    r.kv(L["id"], L["P_kW"], ".2f", "kW")
r.save(c.out("l_load"))
