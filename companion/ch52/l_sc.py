"""Lesson e-sc: three-phase short circuit at the LV bus, peak factor, cable withstand."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
g, t = c.GRID, c.TR
S_b = 1.0e6
u_r, _ = m.tr_r_x(t["u_k"], t["P_k_kW"], t["S_kVA"])
# [start: solve]
z = m.sc_impedance_pu(S_b, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"],
                      t["S_kVA"] * 1e3, t["u_k"], u_r)
Ik = m.sc_current_kA(z, S_b, g["V_lv_V"], g["c_voltage"])
kappa = m.peak_factor(z.real / z.imag)
ip = kappa * math.sqrt(2) * Ik
# [end: solve]
r.kv("Z total", abs(z), ".5f", "pu on 1 MVA")
r.kv("R and X", f"{z.real:.5f} + j{z.imag:.5f}")
r.kv("X/R at the fault", z.imag / z.real, ".3f")
r.kv("initial symmetrical I_k", Ik, ".2f", "kA")
r.kv("peak factor kappa", kappa, ".4f")
r.kv("peak current i_p", ip, ".2f", "kA")
Ik1 = m.sc_current_kA(z, S_b, g["V_lv_V"], 1.0)
r.kv("with c = 1 (no voltage factor)", Ik1, ".2f", "kA")
r.kv("i_p with c = 1", kappa * math.sqrt(2) * Ik1, ".2f", "kA")
r.kv("fault level S_k = sqrt3 V I_k", math.sqrt(3) * 0.4 * Ik, ".2f", "MVA")
r.line()
# transient: numeric closing on a purely R-L circuit
Vm = math.sqrt(2) * 400 / math.sqrt(3)
Zb = 400.0 ** 2 / S_b
R, X = z.real * Zb, z.imag * Zb
L = X / (2 * math.pi * g["f_Hz"])
phi = math.atan2(X, R)
tt, ii = m.sc_transient_numeric(Vm, R, L, g["f_Hz"], phi - math.pi / 2, 0.04, 8001)
r.kv("numeric first peak, worst-case closing", max(abs(ii)) / 1e3, ".2f", "kA")
r.kv("steady-state peak sqrt2 V/Z", Vm / math.hypot(R, X) / 1e3, ".2f", "kA")
r.line()
f = c.FTH
k = m.withstand_k(f["theta_i_C"], f["theta_f_C"], f["beta_C"], f["c_vol_J_m3K"], f["rho20_ohm_m"])
r.kv("withstand constant k", k, ".1f", "A s^0.5 / mm2")
for tcl in (0.1, 0.5, 1.0):
    r.kv(f"min area for I_k and t = {tcl} s", Ik * 1e3 * math.sqrt(tcl) / k, ".1f", "mm2")
r.save(c.out("l_sc"))
