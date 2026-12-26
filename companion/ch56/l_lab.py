r"""Lessons g-use, g-purity, g-flam (laboratory gases).
Raw strings only.  Run from the project root: python -X utf8 companion/ch56/l_lab.py"""
import math
import common as c
import model as m
from homayoun.report import Report

LAB, FLM, CYL = c.LAB, c.FLM, c.CYL
bar = 1.0e5
y_o2 = c.COMP_AIR["O2"] / sum(c.COMP_AIR.values())

# ------------------------------------------------------------- g-use
r = Report()
r.line("Annual laboratory gas and cylinders (A-1111)")
# [start: use]
hours = LAB["hours_per_day"] * LAB["days_per_year"]
usable_L = LAB["cyl_water_L"] * LAB["usable_bar"] * bar / c.P0
use = {
    "carrier (N2 or He)": (LAB["gc_n"] * LAB["carrier_mL_min"] * 1e-3
                           * 60.0 * hours),
    "FID fuel (H2)": LAB["gc_n"] * LAB["h2_mL_min"] * 1e-3 * 60.0 * hours,
    "FID air": LAB["gc_n"] * LAB["air_mL_min"] * 1e-3 * 60.0 * hours,
    "inert cell purge": LAB["inert_cell_L_min"] * 60.0 * 8766.0,
}
# [end: use]
r.kv("hours of instrument work per year", hours, ".0f", "h")
r.kv("usable gas per cylinder", usable_L, ".0f", "L")
r.line()
r.table(["use", "L/year", "cylinders/y"], [[k, v, v / usable_L] for k, v in use.items()],
        ["s", ".4g", ".2f"])
tot = sum(use.values())
r.line()
r.kv("total", tot, ".4g", "L/year")
r.kv("inert-cell share of the volume", 100 * use["inert cell purge"] / tot, ".2f", "%")
r.kv("inert-cell share without FID air", 100 * use["inert cell purge"] / (tot - use["FID air"]), ".2f", "%")
r.kv("instrument carrier / cell purge", use["carrier (N2 or He)"] / use["inert cell purge"], ".5f")
r.kv("cell purge at 0.2 L/min instead", use["inert cell purge"] / 10 / usable_L, ".2f", "cyl/y")
if __name__ == "__main__":
    r.save(c.out("l_use"))

# ------------------------------------------------------------- g-purity
r = Report()
r.line("Impurity from a small leak, against the flow that dilutes it")
# [start: purity]
q = LAB["leak_mL_min"]
def o2_ppm(Q_mL_min):
    return 1e6 * y_o2 * q / (Q_mL_min + q)
# [end: purity]
rows = []
for Q in (30.0, 100.0, 300.0, 2000.0):
    rows.append([Q, o2_ppm(Q), o2_ppm(Q) * 1e-6 * Q])
r.table(["Q mL/min", "O2 ppm", "O2 mL/min"], rows, [".0f", ".3f", ".6f"])
r.line()
r.kv("leak air flow q", q, ".4f", "mL/min")
r.kv("O2 ingress rate q y_O2", q * y_o2, ".6f", "mL/min")
r.kv("same ingress, ppm in carrier 30", o2_ppm(30.0), ".3f")
r.kv("same ingress, ppm in cell 2 L/min", o2_ppm(2000.0), ".4f")
r.kv("ratio of the two ppm", o2_ppm(30.0) / o2_ppm(2000.0), ".2f")
r.kv("flow ratio 2000/30", 2000.0 / 30.0, ".2f")
r.kv("leaks of 10x: carrier ppm", 1e6 * y_o2 * 10 * q / (30.0 + 10 * q), ".3f")
r.kv("a full cylinder of H2 / room volume", m.moles_ideal(CYL["fill_bar_abs"] * bar, CYL["water_L"] * 1e-3, c.T0, c.R) * c.R * c.T0 / c.P0 / FLM["room_m3"], ".4f")
if __name__ == "__main__":
    r.save(c.out("l_purity"))

# ------------------------------------------------------------- g-flam
r = Report()
r.line("Hydrogen in a room: steady fraction, loss of ventilation, a hole (A-1112)")
V = FLM["room_m3"] * 1000.0
Qv = FLM["room_m3"] * FLM["ach_per_h"] * 1000.0 / 60.0           # L/min
# [start: flam]
x_ss = m.flam_steady(FLM["release_L_min"], Qv)
x_alarm = FLM["round_fraction"]
Qg_max = x_alarm * Qv / (1.0 - x_alarm)
t_nov = -V * math.log(1.0 - x_alarm) / FLM["release_L_min"]
# [end: flam]
r.kv("room volume", V, ".0f", "L")
r.kv("ventilation Qv", Qv, ".1f", "L/min")
r.kv("release", FLM["release_L_min"], ".2f", "L/min")
r.kv("steady fraction", x_ss, ".3e")
r.kv("round fraction of the lesson", x_alarm, ".4f")
r.kv("release that reaches it, steady", Qg_max, ".2f", "L/min")
r.kv("loss of ventilation: minutes to the round fraction", t_nov, ".1f", "min")
r.kv("hours", t_nov / 60.0, ".2f", "h")
r.kv("small-fraction form target V/Q", x_alarm * V / FLM["release_L_min"] / 60.0, ".2f", "h")
r.kv("difference exact vs small-fraction", 100 * (t_nov / (x_alarm * V / FLM["release_L_min"]) - 1.0), ".3f", "%")
# the same 3 mm hole at 50 bar, hydrogen
O = c.ORI
A_h = math.pi / 4.0 * (c.ROOM["leak_hole_mm"] * 1e-3) ** 2
M_H2 = c.M_H2 * 1e-3
G_h2 = m.choked_flux(c.ROOM["leak_p_bar_abs"] * bar, c.T0, M_H2, CYL["gamma_H2"], c.R)
Q_h2 = O["Cd"] * A_h * G_h2 / M_H2 * c.R * c.T0 / c.P0 * 1000.0 * 60.0
G_n2 = m.choked_flux(c.ROOM["leak_p_bar_abs"] * bar, c.T0, c.M_N2 * 1e-3, CYL["gamma_N2"], c.R)
Q_n2 = O["Cd"] * A_h * G_n2 / (c.M_N2 * 1e-3) * c.R * c.T0 / c.P0 * 1000.0 * 60.0
r.line()
r.kv("3 mm hole, 50 bar: H2 free-air flow", Q_h2, ".0f", "L/min")
r.kv("same hole, N2", Q_n2, ".0f", "L/min")
r.kv("H2 / N2 volumetric flow", Q_h2 / Q_n2, ".3f")
r.kv("sqrt(M_N2 / M_H2)", math.sqrt(c.M_N2 / c.M_H2), ".3f")
r.kv("seconds to the round fraction, no vent", -V * math.log(1.0 - x_alarm) / Q_h2 * 60.0, ".1f", "s")
r.kv("hydrogen in the room at that time", x_alarm * 100.0, ".2f", "%")
tcyl = m.tank_tau(CYL["water_L"] * 1e-3, A_h, O["Cd"], CYL["gamma_H2"], M_H2, c.T0, c.R)
r.kv("cylinder emptying time constant H2", tcyl, ".1f", "s")
if __name__ == "__main__":
    r.save(c.out("l_flam"))
