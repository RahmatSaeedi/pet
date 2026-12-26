"""Lesson f-batt: battery capacity for the UPS (constant power) and the DC bus (duty cycle)."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
b, u = c.BAT, c.UPS
byid = {L["id"]: L for L in c.all_loads()}
ups_ids = ["it_comms", "cyc_control", "scanner"]
P_ac = sum(byid[i]["P_kW"] * byid[i]["df"] for i in ups_ids) * 1e3
# [start: solve]
P_dc = P_ac / u["eta_inv"]
V_end = b["n_cells"] * b["V_cell_end"]
I_end = m.battery_const_power_current(P_dc, V_end)
C_net = m.peukert_capacity_Ah(
    I_end, u["autonomy_h"], b["H_rate_h"], b["peukert_k"])
C_des = m.battery_design(C_net, b["aging"], b["temp_factor"], b["margin"])
# [end: solve]
r.kv("AC load", P_ac / 1e3, ".2f", "kW")
r.kv("DC power at the battery", P_dc / 1e3, ".2f", "kW")
r.kv("end-of-discharge voltage", V_end, ".0f", "V")
r.kv("current at end of discharge", I_end, ".2f", "A")
r.kv("net capacity (10 h rate)", C_net, ".1f", "Ah")
r.kv("design capacity (x 1.25 x 1.10)", C_des, ".1f", "Ah")
r.kv("same without Peukert (I x t)", I_end * u["autonomy_h"], ".1f", "Ah")
r.kv("Peukert back-check: time at C_net", m.peukert_time_h(C_net, I_end, 10.0, 1.2), ".3f", "h")
r.kv("energy delivered at nominal voltage", P_dc * u["autonomy_h"] / 1e3, ".1f", "kWh")
r.line()
dc = [byid[i] for i in ("reactor_ic", "fire_panels", "emerg_light", "rad_monitor")]
P_d = sum(L["P_kW"] * L["df"] for L in dc) * 1e3
V_dend = b["n_cells_dc"] * b["V_cell_end"]
I_d = P_d / V_dend
duty = [(I_d + 60.0, 1.0 / 60.0), (I_d, u["autonomy_h"] - 1.0 / 60.0)]
Cmax, parts = m.sections_capacity(duty, b["H_rate_h"], b["peukert_k"])
r.kv("DC bus load", P_d / 1e3, ".2f", "kW")
r.kv("DC end voltage", V_dend, ".0f", "V")
r.kv("steady current", I_d, ".1f", "A")
r.kv("section 1 capacity (1 min, +60 A)", parts[0], ".1f", "Ah")
r.kv("section 2 capacity (whole 2 h)", parts[1], ".1f", "Ah")
r.kv("DC design capacity", Cmax * b["aging"] * b["temp_factor"] * b["margin"], ".1f", "Ah")
r.line()
r.line("hand figure of the lesson, recomputed here: ageing and margin removed")
r.kv("UPS design capacity without ageing and margin", C_net, ".1f", "Ah")
r.kv("saving against the design capacity", (1 - C_net / C_des) * 100, ".1f", "%")
r.save(c.out("l_batt"))
