r"""Lessons g-dpte, g-hatch, g-svc.  Raw strings only.
Run from the project root: python -X utf8 companion/ch57/l_g.py"""
import math
import common as c
import model as m
from homayoun.report import Report

TP = c.TPT
muPb = c.mu_total("lead")

# ------------------------------------------------------------- g-dpte
r = Report()
r.line("Double-door port against a plain hatch: activity carried out (A-1132)")
yr = TP["transfers_per_day"] * TP["days_per_year"]
# [start: dpte]
surf = m.dpte_transfer_Bq(TP["surface_Bq_cm2"], TP["door_diameter_mm"],
                          TP["smear_share"])
gap = TP["air_conc_Bq_m3"] * TP["gap_volume_mL"] * 1e-6
open_ = m.open_port_Bq(TP["air_conc_Bq_m3"], TP["open_port_area_cm2"],
                       TP["v_exchange_m_s"], TP["open_time_s"])
per_transfer = surf + gap
# [end: dpte]
r.kv("door area", math.pi / 4 * (TP["door_diameter_mm"] / 10) ** 2, ".1f", "cm2")
r.kv("surface smear per transfer", surf, ".2f", "Bq")
r.kv("air carried in the gap per transfer", gap, ".2f", "Bq")
r.kv("DPTE-type transfer, total", per_transfer, ".2f", "Bq")
r.kv("plain hatch, one opening", open_, ".1f", "Bq")
r.kv("ratio hatch / port", open_ / per_transfer, ".1f")
r.kv("transfers per year", yr, ".0f")
r.kv("per year, port", per_transfer * yr * 1e-3, ".1f", "kBq")
r.kv("per year, hatch", open_ * yr * 1e-6, ".2f", "MBq")
r.line()
rows = []
for sm in (1e-5, 1e-4, 1e-3, 1e-2):
    s_ = m.dpte_transfer_Bq(TP["surface_Bq_cm2"], TP["door_diameter_mm"], sm)
    rows.append([sm, s_, s_ + gap, 100 * s_ / (s_ + gap)])
r.table(["smear share", "surface Bq", "total Bq", "surface %"], rows, [".0e", ".2f", ".2f", ".1f"])
r.line()
r.kv("smear share at which surface = gap air", gap / m.dpte_transfer_Bq(TP["surface_Bq_cm2"], TP["door_diameter_mm"], 1.0), ".2e")
r.kv("hatch at a cell concentration 100 times lower", m.open_port_Bq(TP["air_conc_Bq_m3"] / 100, TP["open_port_area_cm2"], TP["v_exchange_m_s"], TP["open_time_s"]), ".1f", "Bq")
if __name__ == "__main__":
    r.save(c.out("l_dpte"))

# ------------------------------------------------------------- g-hatch
r = Report()
r.line("A vial in a lead container: kerma at the hand during a carry (A-1133)")
Ht = c.HAT
rows = []
# [start: hatch]
for n in ("Lu-177", "I-131"):
    kept, _ = c.weights(n)
    for x in Ht["container_Pb_mm"]:
        K0 = m.kerma_rate(Ht["vial_GBq"] * 1000.0, c.GK(n),
                          Ht["hand_distance_m"])
        # no wall: nothing is dropped
        T = 1.0 if x == 0 else m.transmission(kept, muPb, x / 10.0)
        rows.append([n, x, T, K0 * T, K0 * T * Ht["carry_time_s"] / 3600.0])
# [end: hatch]
r.kv("vial", Ht["vial_GBq"], ".1f", "GBq")
r.kv("hand distance", Ht["hand_distance_m"], ".2f", "m")
r.kv("carry time", Ht["carry_time_s"], ".0f", "s")
r.table(["nuclide", "Pb mm", "T", "uGy/h", "uGy per carry"], rows, ["s", ".0f", ".3e", ".3e", ".3e"])
r.line()
for n in ("Lu-177", "I-131"):
    sub = [q for q in rows if q[0] == n]
    r.kv(f"{n} unshielded kerma per carry", sub[0][4], ".3f", "uGy")
    r.kv(f"{n} per year, unshielded", sub[0][4] * Ht["transfers_per_week"] * 50, ".1f", "uGy")
    r.kv(f"{n} reduction per added 10 mm Pb (mean, 0 to 30)", (sub[0][4] / sub[-1][4]) ** (1 / 3), ".2f")
r.kv("I-131 per-year kerma at 30 mm, hand", [q for q in rows if q[0] == "I-131"][-1][4] * Ht["transfers_per_week"] * 50, ".4f", "uGy")
if __name__ == "__main__":
    r.save(c.out("l_hatch"))

# ------------------------------------------------------------- g-svc
r = Report()
r.line("Services through the wall: leak budget and the air they bring (A-1130)")
S = c.SVC
CONS56 = c.data.reg("aux56.consumers")
SUP56 = c.data.reg("aux56.supply")
n_pen = S["penetrations"]
# [start: svc]
leak_pen = n_pen * S["leak_per_penetration_pct_per_h"]
leak_total = c.CAIR["leak_pct_per_h_at_test"]
V_free = m.free_air_per_stroke_L(CONS56["stroke_V_L"],
                                 SUP56["p_gauge_bar"], c.P_ATM)
# L/min of free air
Q_act = S["cell_actuators"] * V_free * S["actuator_cycles_per_h"] / 60.0
# [end: svc]
r.kv("penetrations", n_pen, "d")
r.kv("leak per penetration at the test pressure", S["leak_per_penetration_pct_per_h"], ".3f", "%/h")
r.kv("all penetrations", leak_pen, ".3f", "%/h")
r.kv("cell total (Chapter 57 test)", leak_total, ".3f", "%/h")
r.kv("penetrations as a share of the cell leak", 100 * leak_pen / leak_total, ".1f", "%")
r.kv("rest of the cell (doors, ports, seams)", leak_total - leak_pen, ".3f", "%/h")
r.line()
r.kv("free air per stroke (Chapter 56 inputs)", V_free, ".3f", "L")
r.kv("in-cell actuators x strokes", S["cell_actuators"] * S["actuator_cycles_per_h"], ".0f", "per h")
r.kv("compressed air used by the cell", Q_act, ".3f", "L/min")
r.kv("plant use, Chapter 56 key air.use_free_L_min", c.ho(56, "air.use_free_L_min"), ".2f", "L/min")
r.kv("the cell as an ADDITION to that use (base: Chapter 56 use)", 100 * Q_act / c.ho(56, "air.use_free_L_min"), ".2f", "%")
r.kv("the cell as a SHARE of the grown total (base: use + cell)", 100 * Q_act / (c.ho(56, "air.use_free_L_min") + Q_act), ".2f", "%")
r.kv("twice the actuators, as an addition", 100 * 2 * Q_act / c.ho(56, "air.use_free_L_min"), ".2f", "%")
r.kv("twice the actuators, as a share of the grown total", 100 * 2 * Q_act / (c.ho(56, "air.use_free_L_min") + 2 * Q_act), ".2f", "%")
Qex = m.exhaust_m3_s(c.CAIR["V_m3"], c.ACH_CELL_H) * 1000 * 60
r.kv("cell exhaust", Qex, ".0f", "L/min")
r.kv("actuator exhaust as a share of the cell exhaust", 100 * Q_act / Qex, ".2f", "%")
r.kv("largest clear angle, 30 mm bore, 100 mm wall", m.theta_clear_deg(30.0, 100.0), ".1f", "deg")
if __name__ == "__main__":
    r.save(c.out("l_svc"))
