"""WE 52-4 (A): short-circuit current at a sub-panel behind a cable, minimum and maximum, and cable withstand."""
import math

import common as c
import model as m
from homayoun.report import Report

W = c.R("we_inputs")["we4"]
g = c.GRID
r = Report()
S_b = 1.0e6
# [start: solve]
u_r = W["P_k_kW"] / W["S_tr_kVA"]
z_net = m.sc_impedance_pu(S_b, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"],
                          W["S_tr_kVA"] * 1e3, W["u_k"], u_r)
Zb = g["V_lv_V"] ** 2 / S_b
def z_cable(T_C):
    Rk = m.cable_R_per_km(W["cable_mm2"], T_C) * W["cable_m"] / 1000.0
    Xk = c.CAB["x_ohm_km"] * W["cable_m"] / 1000.0
    return complex(Rk, Xk) / Zb
z_max = z_net + z_cable(20.0)                 # cold cable: largest current
z_min = z_net + z_cable(c.CAB["T_max_C"])     # hot cable: smallest current
I_bus = m.sc_current_kA(z_net, S_b, g["V_lv_V"], 1.0)
I_max = m.sc_current_kA(z_max, S_b, g["V_lv_V"], 1.10)
I_min = m.sc_current_kA(z_min, S_b, g["V_lv_V"], 0.95)
# [end: solve]
k = m.withstand_k(c.FTH["theta_i_C"], c.FTH["theta_f_C"], c.FTH["beta_C"],
                  c.FTH["c_vol_J_m3K"], c.FTH["rho20_ohm_m"])
S_need = I_max * 1e3 * math.sqrt(W["t_clear_s"]) / k
r.kv("transformer 630 kVA, u_k 4 %: u_r", u_r, ".5f")
r.kv("fault level at the transformer terminals", I_bus, ".2f", "kA")
r.kv("cable impedance at 20 C (pu on 1 MVA)", abs(z_cable(20.0)), ".4f")
r.kv("max fault current at the panel (c 1.10)", I_max, ".2f", "kA")
r.kv("min fault current at the panel (c 0.95)", I_min, ".2f", "kA")
r.kv("ratio max / min", I_max / I_min, ".3f")
r.kv("withstand constant k", k, ".1f")
r.kv("area needed for I_max for 0.4 s", S_need, ".1f", "mm2")
r.kv("area of the cable", W["cable_mm2"], ".0f", "mm2")
r.kv("energy-let-through I2 t allowed by the cable", (k * W["cable_mm2"]) ** 2 / 1e6, ".1f", "MA2 s")
r.kv("I2 t of the fault", (I_max * 1e3) ** 2 * W["t_clear_s"] / 1e6, ".1f", "MA2 s")
z2 = c.GRID["V_lv_V"] * 0.95 / math.sqrt(3) / 1e3
zp = z_net + 2 * z_cable(c.CAB["T_max_C"])
r.kv("transformer R, X", f"{(m.tr_r_x(W['u_k'], W['P_k_kW'], W['S_tr_kVA'])[0]) * 160 / 630 * 1e3:.2f}, {(m.tr_r_x(W['u_k'], W['P_k_kW'], W['S_tr_kVA'])[1]) * 160 / 630 * 1e3:.2f} mohm")
r.kv("sum R, X hot; abs", f"{(z_min * Zb).real * 1e3:.1f}, {(z_min * Zb).imag * 1e3:.1f}; {abs(z_min) * Zb * 1e3:.1f} mohm")
r.kv("fault between two lines, minimum", I_min * math.sqrt(3) / 2, ".2f", "kA")
r.kv("line to protective conductor of the same size, minimum", z2 / abs(zp * Zb), ".2f", "kA")
r.save(c.out("we4"))
