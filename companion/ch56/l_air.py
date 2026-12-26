r"""Lessons c-demand, c-receiver, c-moisture, c-quality, c-fail.
Raw strings only.  Run from the project root: python -X utf8 companion/ch56/l_air.py"""
import math
import common as c
import model as m
from homayoun.report import Report

CONS, SUP, MOI, FIL = c.CONS, c.SUP, c.MOI, c.FIL
P0 = c.P0
pg = SUP["p_gauge_bar"]

# ------------------------------------------------------------- c-demand
r = Report()
r.line("Compressed-air demand at the classroom supply pressure (A-1102, A-1103)")
# [start: demand]
items = m.demand_items(CONS, pg, P0, c.SHOT_FREE_L)
Q_use = sum(q for _, q in items)
Q_c = m.capacity_from_use(Q_use, SUP["leak_share"], SUP["growth"])
Q_up = m.capacity_uplift(Q_use, SUP["leak_share"], SUP["growth"])
# [end: demand]
r.kv("free air per valve stroke", m.free_air_per_stroke_L(CONS["stroke_V_L"], pg, P0), ".4f", "L")
r.kv("free air per damper stroke", m.free_air_per_stroke_L(CONS["damper_V_L"], pg, P0), ".4f", "L")
r.kv("free air per transfer shot", c.SHOT_FREE_L, ".3f", "L")
r.line()
r.table(["consumer", "L/min", "share %"], [[n, q, 100 * q / Q_use] for n, q in items],
        ["s", ".3f", ".2f"])
r.line()
r.kv("average use Q_use", Q_use, ".3f", "L/min free air")
r.kv("capacity, leak as share of output", Q_c, ".3f", "L/min")
r.kv("capacity, leak as uplift on use", Q_up, ".3f", "L/min")
r.kv("ratio of the two readings", Q_c / Q_up, ".4f")
r.kv("capacity in m3/min", Q_c / 1000.0, ".4f")
r.kv("leak flow in the first reading", Q_c * SUP["leak_share"] / (1 + SUP["growth"]), ".3f", "L/min")
if __name__ == "__main__":
    r.save(c.out("l_demand"))

# ------------------------------------------------------------- c-receiver
r = Report()
r.line("Receiver: ride-through, cycling and size")
V = SUP["receiver_m3"] + SUP["pipe_m3"]
# [start: receiver]
dp = pg - SUP["p_low_gauge_bar"]
t_cycle_min = 4 * SUP["receiver_m3"] * dp * 1e5 / P0 / (Q_c / 60000.0)
V_need = m.receiver_for_starts(Q_c, dp, SUP["max_starts_per_h"], P0)
Q_ess = Q_use * SUP["essential_share"]
t_ride = m.receiver_time_s(V, pg, SUP["p_min_actuator_gauge_bar"], Q_ess, P0)
# [end: receiver]
r.kv("storage volume (receiver + pipe)", V, ".2f", "m3")
r.kv("pressure window (loaded to unloaded)", dp, ".2f", "bar")
r.kv("shortest cycle at half load", t_cycle_min, ".1f", "s")
r.kv("starts per hour at half load", 3600 / t_cycle_min, ".2f")
r.kv("receiver for 10 starts/h", V_need, ".4f", "m3")
r.kv("essential demand in the trip", Q_use * SUP["essential_share"], ".2f", "L/min")
r.kv("ride-through to the actuator minimum", t_ride, ".1f", "s")
r.kv("ride-through, all consumers on", m.receiver_time_s(V, pg, SUP["p_min_actuator_gauge_bar"], Q_use, P0), ".1f", "s")
Qs = [0.1, 0.25, 0.5, 0.75, 0.9]
rows = [[x, m.cycle_time_s(SUP["receiver_m3"], dp, Q_c, x * Q_c, P0)] for x in Qs]
r.line()
r.table(["Q/Qc", "cycle s"], rows, [".2f", ".1f"])
if __name__ == "__main__":
    r.save(c.out("l_receiver"))

# ------------------------------------------------------------- c-moisture
r = Report()
r.line("Moisture: condensate and dew points (IF97 above 0.01 C, A-1104)")
# [start: moisture]
Mr = c.M_H2O / c.M_AIR
ps_amb = c.psat(MOI["T_amb_C"])
pw = MOI["RH"] * ps_amb
w_in = m.mixing_ratio(pw, P0, Mr)
p_line = P0 + pg * 1e5
w_out = m.mixing_ratio(c.psat(MOI["T_after_C"]), p_line, Mr)
# [end: moisture]
rho_dry = (P0 - pw) * c.M_AIR * 1e-3 / (c.R * (MOI["T_amb_C"] + 273.15))
r.kv("saturation pressure at 30 C", ps_amb, ".1f", "Pa")
r.kv("partial pressure of water, RH 0.60", pw, ".1f", "Pa")
r.kv("mixing ratio at intake", w_in * 1000, ".4f", "g/kg dry air")
r.kv("dry-air density at intake", rho_dry, ".4f", "kg/m3")
r.kv("water per m3 of intake air", w_in * rho_dry * 1000, ".3f", "g")
r.kv("line pressure (absolute)", p_line / 1e5, ".4f", "bar")
r.kv("psat at after-cooler outlet 35 C", c.psat(MOI["T_after_C"]), ".1f", "Pa")
r.kv("mixing ratio leaving the cooler", w_out * 1000, ".4f", "g/kg dry air")
cond = (w_in - w_out) * rho_dry * 1000
r.kv("condensate per m3 of intake air", cond, ".3f", "g")
r.kv("share of intake water condensed", 100 * (w_in - w_out) / w_in, ".2f", "%")
r.kv("pressure dew point leaving cooler", MOI["T_after_C"], ".1f", "C")
x_w = c.psat(MOI["T_after_C"]) / p_line
adp = m.invert_psat(x_w * P0, c.psat)
r.kv("same air expanded to 1 atm: dew point", adp, ".2f", "C")
r.line()
rows = []
for pdp in (MOI["T_cold_pipe_C"], MOI["pdp_refrigerated_C"], MOI["pdp_desiccant_C"]):
    xw = c.psat(pdp) / p_line
    rows.append([pdp, c.psat(pdp), xw * 1e6, m.invert_psat(xw * P0, c.psat)])
r.table(["pdp C", "psat Pa", "x_w ppmv", "atm dew C"], rows, [".1f", ".2f", ".1f", ".2f"])
r.line()
r.kv("ice extension psat(-40 C)", c.psat(-40.0), ".3f", "Pa")
if __name__ == "__main__":
    r.save(c.out("l_moisture"))

# ------------------------------------------------------------- c-quality
r = Report()
r.line("Oil carry-over through series filters (A-1105)")
# [start: filters]
pens = FIL["penetration_stages"]
cum = []
mass = FIL["oil_aerosol_mg_m3"]
for P in pens:
    mass *= P
    cum.append(mass)
# [end: filters]
rows = [[i + 1, p, mm] for i, (p, mm) in enumerate(zip(pens, cum))]
r.table(["stage", "penetration", "mg/m3 after"], rows, ["d", ".3g", ".4g"])
r.kv("product of the three", m.stage_product(pens), ".3e")
r.kv("ng/m3 after stage 3", cum[-1] * 1e6, ".4g", "ng/m3")
r.kv("ratio of last to first stage", pens[-1] / pens[0], ".3g")
if __name__ == "__main__":
    r.save(c.out("l_filters"))

# ------------------------------------------------------------- c-fail
r = Report()
r.line("Loss of the duty compressor: pair unavailability with a common-cause share")
u, b = c.REL["u_comp"], c.REL["beta"]
# [start: pair]
U0 = u * u
U_beta = m.unavailability_two(u, b)
# [end: pair]
r.kv("one machine unavailability u", u, ".3f")
r.kv("pair, independent u^2", U0, ".5f")
r.kv("pair with beta 0.10", U_beta, ".5f")
r.kv("ratio", U_beta / U0, ".3f")
r.kv("common-cause part  beta u", b * u, ".5f")
r.kv("independent part ((1-beta) u)^2", ((1 - b) * u) ** 2, ".5f")
r.kv("hours per year, independent", 8766 * U0, ".2f")
r.kv("hours per year, with beta", 8766 * U_beta, ".2f")
r.kv("ride-through / cycle time", t_ride / t_cycle_min, ".3f")
if __name__ == "__main__":
    r.save(c.out("l_fail"))
