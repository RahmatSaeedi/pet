"""Plot data of Chapter 52 (diagrams/data/ch52-*.csv): numbers only."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

# three-phase waveforms and total power (phi = 30 deg)
th = np.linspace(0, 2 * math.pi, 361)
phi = math.radians(30)
rows = []
for x in th:
    pa = math.cos(x) * math.cos(x - phi)
    pb = math.cos(x - 2 * math.pi / 3) * math.cos(x - 2 * math.pi / 3 - phi)
    pc = math.cos(x + 2 * math.pi / 3) * math.cos(x + 2 * math.pi / 3 - phi)
    rows.append([math.degrees(x), pa, pb, pc, pa + pb + pc])
write_csv("diagrams/data/ch52-threephase.csv", ["deg", "pa", "pb", "pc", "sum"], rows)

# time-current curves
I = np.geomspace(500, 20000, 60)
rows = []
for i in I:
    rows.append([i, m.iec_inverse_time(i / 200.0, 0.10), m.iec_inverse_time(i / 400.0, 0.30)])
write_csv("diagrams/data/ch52-timecurrent.csv", ["I", "t_dn", "t_up"], rows)

# harmonic spectra
a6 = m.fourier_coeffs(lambda x: m.six_pulse_current(x, 1.0), 25)
a12 = m.fourier_coeffs(m.twelve_pulse_current, 25)
# the fundamental (h = 1, ratio 1) is left out: it would be 4 times the axis
rows = [[h, a6[h] / a6[1], a12[h] / a12[1]] for h in range(2, 26)]
write_csv("diagrams/data/ch52-harm.csv", ["h", "six", "twelve"], rows)

# Peukert capacity needed against duration for the UPS current
b, u = c.BAT, c.UPS
I_end = m.battery_const_power_current(28.2e3 / u["eta_inv"], b["n_cells"] * b["V_cell_end"])
rows = []
for t in np.linspace(0.1, 8.0, 40):
    rows.append([t, m.peukert_capacity_Ah(I_end, t, b["H_rate_h"], b["peukert_k"]), I_end * t])
write_csv("diagrams/data/ch52-peukert.csv", ["t", "peukert", "linear"], rows)
print("figures: 4 csv written")

# DC link of the scanner supply: 560 V, 4 mF, constant power (register A-1025)
import night as nt
P = nt.BY["scanner"]["P"] * 1e3 / 2          # one scanner, one capacitor
rows = []
for k in range(0, 87):
    t = k * 0.5e-3
    rows.append([t * 1e3, math.sqrt(max(560.0 ** 2 - 2 * P * t / 4e-3, 0.0))])
write_csv("diagrams/data/ch52-dclink.csv", ["ms", "V"], rows)
# connected and coincident power of the ten evening loads
L = nt.ten()
write_csv("diagrams/data/ch52-loads.csv", ["k", "conn", "P"], [[k, x["P_kW"], x["P"]] for k, x in enumerate(L)])
print("figures: 2 more csv")
