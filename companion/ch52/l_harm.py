"""Lesson g-harm: the six-pulse current spectrum, THD, and the voltage it makes at the bus."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
h_ = c.HAR
# [start: solve]
amps = m.fourier_coeffs(lambda th: m.six_pulse_current(th, 1.0), 49)
thd6 = m.thd(amps)
rel = {h: a / amps[1] for h, a in amps.items() if a / amps[1] > 1e-3}
amps12 = m.fourier_coeffs(m.twelve_pulse_current, 49)
thd12 = m.thd(amps12)
# [end: solve]
r.kv("fundamental amplitude, 4 sqrt3 / (2 pi)", amps[1], ".5f", "pu of I_dc")
r.kv("analytic 2 sqrt 3 / pi", 2 * math.sqrt(3) / math.pi, ".5f")
r.line()
r.table(["h", "numeric / fund", "1/h", "12-pulse / fund"],
        [[h, a, 1.0 / h, amps12[h] / amps12[1]] for h, a in rel.items() if h < 26],
        [".0f", ".5f", ".5f", ".5f"])
r.kv("THD six-pulse (to h = 49)", thd6 * 100, ".2f", "%")
r.kv("THD twelve-pulse (to h = 49)", thd12 * 100, ".2f", "%")
r.kv("limit sqrt(sum 1/h^2), h = 6k+-1", math.sqrt(math.pi ** 2 / 9 - 1), ".4f", "(infinite series)")
r.line()
P_rect = c.CYC["P_in_beam_kW"] * c.CYC["rect_share"] * 1e3
V_ph = c.GRID["V_lv_V"] / math.sqrt(3)
I1 = P_rect / (math.sqrt(3) * c.GRID["V_lv_V"] * 0.95)
g, t = c.GRID, c.TR
u_r, _ = m.tr_r_x(t["u_k"], t["P_k_kW"], t["S_kVA"])
z = m.sc_impedance_pu(1e6, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"], t["S_kVA"] * 1e3, t["u_k"], u_r)
X_sc = z.imag * (g["V_lv_V"] ** 2 / 1e6)
amps_rel = {h: a / amps[1] for h, a in amps.items()}
Vh = m.voltage_distortion(amps_rel, I1, X_sc, V_ph)
r.kv("rectifier active power", P_rect / 1e3, ".1f", "kW")
r.kv("fundamental line current", I1, ".1f", "A")
r.kv("source reactance at the bus", X_sc * 1e3, ".3f", "mohm")
for h in (5, 7, 11, 13):
    r.kv(f"V_{h} / V_phase", Vh[h] / V_ph * 100, ".3f", "%")
thdv = math.sqrt(sum(v ** 2 for v in Vh.values())) / V_ph
r.kv("THD of voltage (RMS sum, h <= 49)", thdv * 100, ".3f", "%")
r.save(c.out("l_harm"))
