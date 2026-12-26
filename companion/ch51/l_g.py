"""Lesson f-drop: pressure drop, fan curve, system curve and the operating point."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

FN, OP, NET = c.R("fan"), c.R("opening"), c.R("network")
rho = OP["rho_air_kg_m3"]


def fan_dp(q, dp0=FN["dp0_Pa"], q0=FN["q0_m3_s"]):
    return dp0 * (1.0 - (q / q0) ** 2)


def sys_dp(q, fl=1.0):
    return FN["k_sys_Pa_per_m3s2"] * q * q + fl * FN["dp_filters_clean_Pa"] * q / FN["q_filter_ref_m3_s"]


def op_point(fl=1.0, dp0=FN["dp0_Pa"], q0=FN["q0_m3_s"]):
    """Solve dp0 (1 - q^2/q0^2) = k q^2 + fl a q  -> A q^2 + B q - dp0 = 0."""
    a = FN["dp_filters_clean_Pa"] / FN["q_filter_ref_m3_s"]
    A = dp0 / q0 ** 2 + FN["k_sys_Pa_per_m3s2"]
    B = fl * a
    q = (-B + math.sqrt(B * B + 4 * A * dp0)) / (2 * A)
    return q, fan_dp(q, dp0, q0), A, B


r = Report()
Ad = math.pi * FN["duct_D_m"] ** 2 / 4.0
r.kv("duct area pi D^2/4", Ad, ".5f", "m2")
q, dpo, A, B = op_point(1.0)
v = q / Ad
r.kv("operating flow, clean filters", q, ".5f", "m3/s")
r.kv("operating pressure, clean filters", dpo, ".3f", "Pa")
r.kv("check: system curve at that flow", sys_dp(q), ".3f", "Pa")
r.kv("quadratic coefficient A = dp0/q0^2 + k", A, ".4f")
r.kv("linear coefficient B = filter drop per unit flow", B, ".4f")
r.kv("discriminant B^2 + 4 A dp0", B * B + 4 * A * FN["dp0_Pa"], ".1f")
r.kv("filter part of the drop", B * q, ".3f", "Pa")
r.kv("quadratic part of the drop", FN["k_sys_Pa_per_m3s2"] * q * q, ".3f", "Pa")
r.kv("air power q dp", q * dpo, ".2f", "W")
r.line()
r.line("duct estimate (velocity pressure, fittings, friction):")
r.kv("mean duct velocity q/A", v, ".4f", "m/s")
qd = 0.5 * rho * v * v
r.kv("velocity pressure rho v^2/2", qd, ".4f", "Pa")
r.kv("fittings K * velocity pressure", FN["K_fittings"] * qd, ".3f", "Pa")
fl_ = FN["duct_f"] * FN["duct_L_m"] / FN["duct_D_m"]
r.kv("friction number f L / D", fl_, ".4f")
r.kv("friction f L/D * velocity pressure", fl_ * qd, ".3f", "Pa")
k_duct = (FN["K_fittings"] + fl_) * 0.5 * rho / Ad ** 2
r.kv("duct share of the system constant", k_duct, ".3f", "Pa/(m3/s)^2")
r.kv("share of the system constant k", k_duct / FN["k_sys_Pa_per_m3s2"], ".4f")
r.line()
r.line("loaded filters (drop multiplied by f):")
rows = []
for fl in (1.0, 1.5, 2.0, 3.0, 5.0):
    qq, dd, _, _ = op_point(fl)
    rows.append((fl, qq, dd))
    r.line(f"  f = {fl:3.1f}: flow {qq:.5f} m3/s ({qq / q:.4f} of clean), dp {dd:7.3f} Pa")
ql, dl, _, _ = op_point(FN["loaded_factor"])
r.kv("flow fall at f = 2", 1 - ql / q, ".4f")
r.line()
r.line("fan laws: speed ratio s scales q by s and dp by s^2:")
for s in (0.8, 0.9, 1.0, 1.1):
    qq, dd, _, _ = op_point(1.0, FN["dp0_Pa"] * s * s, FN["q0_m3_s"] * s)
    r.line(f"  s = {s:3.1f}: flow {qq:.5f} m3/s ({qq / q:.4f} of base), dp {dd:7.3f} Pa")
q2, d2, _, _ = op_point(2.0, FN["dp0_Pa"] * 1.1 ** 2, FN["q0_m3_s"] * 1.1)
r.kv("speed 1.1 with f = 2: flow", q2, ".5f", "m3/s")
r.kv("flow regained against the clean base (ratio)", q2 / q, ".4f")
r.kv("power ratio, loaded fast / clean base", q2 * d2 / (q * dpo), ".4f")
r.line()
r.line("room-pressure consequence (cascade of the network lesson, all flows scaled):")
p0, f0, res0 = m.solve_cascade(NET, OP["Cd"], rho)
sc = ql / q
NET2 = dict(NET)
for k in ("supply_corridor_m3_s", "extract_lab_m3_s", "extract_cell_m3_s"):
    NET2[k] = NET[k] * sc
p2, f2, res2 = m.solve_cascade(NET2, OP["Cd"], rho)
r.kv("scale factor on all three flows", sc, ".4f")
r.kv("pressures at design (corridor, lab, cell)", " ".join(f"{x:.3f}" for x in p0), "", "Pa")
r.kv("pressures with flows scaled", " ".join(f"{x:.3f}" for x in p2), "", "Pa")
r.kv("ratio of the lab-to-cell step", (p2[1] - p2[2]) / (p0[1] - p0[2]), ".4f")
r.kv("ratio of the corridor-to-lab step", (p2[0] - p2[1]) / (p0[0] - p0[1]), ".4f")
# hall-size room: air changes of the 120 m3 room at the operating flow
V = c.R("mixing")["room_volume_m3"]
r.kv("air changes per hour if the whole flow served the 120 m3 room", q * 3600 / V, ".2f", "1/h")
r.save(c.out("l_f_drop"))
c.publish(drop_q=q, drop_dp=dpo, drop_q_loaded=ql, drop_dp_loaded=dl, drop_scale=sc, drop_kduct=k_duct)
