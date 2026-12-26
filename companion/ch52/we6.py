"""WE 52-6 (E, extra): harmonic voltage at the bus as the six-pulse share of the cyclotron grows."""
import math

import common as c
import model as m
from homayoun.report import Report

W = c.R("we_inputs")["we6"]
g, t = c.GRID, c.TR
r = Report()
u_r, _ = m.tr_r_x(t["u_k"], t["P_k_kW"], t["S_kVA"])
z = m.sc_impedance_pu(1e6, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"], t["S_kVA"] * 1e3, t["u_k"], u_r)
X_sc = z.imag * g["V_lv_V"] ** 2 / 1e6
V_ph = g["V_lv_V"] / math.sqrt(3)
a6 = m.fourier_coeffs(lambda th: m.six_pulse_current(th, 1.0), 49)
a12 = m.fourier_coeffs(m.twelve_pulse_current, 49)
rel6 = {h: a / a6[1] for h, a in a6.items()}
rel12 = {h: a / a12[1] for h, a in a12.items()}
# [start: solve]
rows = []
for share in W["rect_shares"]:
    I1 = (c.CYC["P_in_beam_kW"] * share * 1e3
          / (math.sqrt(3) * g["V_lv_V"] * 0.95))
    v6 = m.voltage_distortion(rel6, I1, X_sc, V_ph)
    v12 = m.voltage_distortion(rel12, I1, X_sc, V_ph)
    t6 = math.sqrt(sum(v ** 2 for v in v6.values())) / V_ph * 100
    t12 = math.sqrt(sum(v ** 2 for v in v12.values())) / V_ph * 100
    rows.append([share, I1, t6, t12])
# [end: solve]
r.table(["share", "I1 A", "THDv 6p %", "THDv 12p %"], rows, [".2f", ".1f", ".3f", ".3f"])
r.kv("ratio of the 12-pulse to the 6-pulse THDv", rows[0][3] / rows[0][2], ".4f")
r.kv("ratio of the current THDs", m.thd(a12) / m.thd(a6), ".4f")
r.save(c.out("we6"))
