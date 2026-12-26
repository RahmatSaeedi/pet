"""WE 52-1 (D): non-safety load list of a radiopharmacy building and generator sizing."""
import common as c
import model as m
from homayoun.report import Report

W = c.R("we_inputs")
d = c.DSL
r = Report()
# [start: solve]
loads = [dict(L, cls=3) for L in W["we1_loads"]]
P, Q, S = m.load_totals(loads)
conn = sum(L["P_kW"] for L in loads)
need = max(P * d["margin"] / d["pf"], S * d["margin"])
size = m.choose_size(need, W["we1_menu_kVA"])
S_start = m.motor_start_kVA(W["we1_largest_motor_kW"], c.MOT["eta_motor"],
                            c.MOT["pf_motor"], c.MOT["lr_multiple"])
dip = m.dip_at_gen(S_start, size, d["Xd2_pu"])
size_dip = size
while m.dip_at_gen(S_start, size_dip, d["Xd2_pu"]) > d["dV_max"]:
    size_dip = m.choose_size(size_dip + 1.0, W["we1_menu_kVA"])
# [end: solve]
r.table(["load", "kW", "df", "pf", "P kW", "Q kvar"],
        [[L["id"], L["P_kW"], L["df"], L["pf"], L["P_kW"] * L["df"],
          L["P_kW"] * L["df"] * (1 / L["pf"] ** 2 - 1) ** 0.5] for L in loads],
        ["s", ".1f", ".1f", ".2f", ".2f", ".2f"])
r.kv("connected load", conn, ".1f", "kW")
r.kv("demand P", P, ".2f", "kW")
r.kv("demand Q", Q, ".2f", "kvar")
r.kv("demand S", S, ".2f", "kVA")
r.kv("power factor", P / S, ".3f")
r.kv("need from kW: P x 1.10 / 0.8", P * d["margin"] / d["pf"], ".1f", "kVA")
r.kv("need from kVA: S x 1.10", S * d["margin"], ".1f", "kVA")
r.kv("chosen size", size, ".0f", "kVA")
r.kv("start kVA of the largest motor (22 kW)", S_start, ".1f", "kVA")
r.kv("voltage dip at the generator", dip * 100, ".2f", "%")
r.kv("classroom dip ceiling", d["dV_max"] * 100, ".0f", "%")
r.kv("size that also meets the ceiling", size_dip, ".0f", "kVA")
r.kv("dip at that size", m.dip_at_gen(S_start, size_dip, d["Xd2_pu"]) * 100, ".2f", "%")
r.save(c.out("we1"))
