"""Hand figures of the lessons, recomputed lesson by lesson (running case and common tools)."""
import math

import common as c
import model as m
import night as n
from homayoun.report import Report, write_csv

r = Report()
def kv(a, *k):
    if len(a) > 40:
        r.line(a); a = " "
    r.kv(a, *k)

r.line("c-ac: kettle")
P, V = 2000.0, 230.0
kv("I, R", f"{P / V:.2f} A, {V * V / P:.2f} ohm")
kv("1 kg water 20 to 100 C", f"{4.18 * 80:.0f} kJ, {4.18 * 80 / 2:.0f} s, {4.18 * 80 / 3600:.3f} kWh")
kv("sin2 at 0,30..150 deg", ", ".join(f"{math.sin(math.radians(a)) ** 2:.2f}" for a in range(0, 180, 30)))
kv("peak of 230 V", V * math.sqrt(2), ".1f", "V")
kv("loss in 1 ohm for 20 kW at 230 V / 20 kV", f"{(20e3 / 230) ** 2:.0f} / {(20e3 / 20e3) ** 2:.0f} W")
write_csv("diagrams/data/ch52-sin2.csv", ["deg", "v", "v2"],
          [[a, math.sin(math.radians(a)), math.sin(math.radians(a)) ** 2] for a in range(0, 361, 5)])
r.line("c-power: one fan of 22.5 kW, pf 0.85")
P = n.FAN; S = P / .85; Q = math.sqrt(S * S - P * P); ph = math.degrees(math.acos(.85))
kv("S, Q, angle, delay", f"{S:.1f} kVA, {Q:.1f} kvar, {ph:.1f} deg, {ph / 360 * 20:.2f} ms")
Qc = m.pf_correction_kvar(P, .85, .95)
kv("capacitor to 0.95", f"{Qc:.2f} kvar, S {P / .95:.1f} kVA, less {100 * (1 - .85 / .95):.1f} %")
P1, P2 = 45.0, 32.0
S1, S2 = P1 / .85, P2 / 1.0
Q1 = P1 * math.tan(math.acos(.85))
kv("45 kW at 0.85 + 32 kW at 1.0", f"S {math.hypot(P1 + P2, Q1):.1f}, arithmetic {S1 + S2:.1f}")
write_csv("diagrams/data/ch52-late.csv", ["ms", "v", "i", "p"],
          [[a / 18, math.sin(math.radians(a)), .7 * math.sin(math.radians(a - ph)),
            1.4 * .7 * math.sin(math.radians(a)) * math.sin(math.radians(a - ph))] for a in range(0, 361, 5)])
r.line("c-three")
for a in (0, 30, 90, 200):
    v = [math.sin(math.radians(a - 120 * k)) for k in range(3)]
    kv(f"  at {a} deg", ", ".join(f"{x:+.3f}" for x in v) + f"; {sum(v):+.2f}; {sum(x * x for x in v):.3f}")
kv("fan current three-phase / single", f"{S * 1e3 / m.SQRT3 / 400:.1f} / {S * 1e3 / 230:.1f} A")
kv("neutral 40, 10, 10 A", abs(sum(x * complex(math.cos(2 * math.pi * k / 3), math.sin(2 * math.pi * k / 3)) for k, x in enumerate((40, 10, 10)))), ".1f", "A")
kv("400 / sqrt3", 400 / m.SQRT3, ".1f", "V")
r.line("d-load: kettles and coincidence")
kv("ten kettles, 3 min in 30, mean on", 10 * 3 / 30, ".1f")
kv("P(more than 3 of 10 at 0.1)", 1 - sum(math.comb(10, k) * .1 ** k * .9 ** (10 - k) for k in range(4)), ".4f")
r.line("d-xfmr")
T = c.TR; Pt, Qt, St, _ = n.totals()
b = St / T["S_kVA"]
kv("loading, copper loss", f"{b:.4f}, {b * b * T['P_k_kW']:.3f} kW")
kv("efficiency at evening load", 100 * Pt / (Pt + T["P0_kW"] + b * b * T["P_k_kW"]), ".2f", "%")
kv("no-load energy per year, one / two", f"{T['P0_kW'] * 8.76:.1f} / {2 * T['P0_kW'] * 8.76:.1f} MWh")
ur, ux = m.tr_r_x(T["u_k"], T["P_k_kW"], T["S_kVA"])
kv("full-load loss, best loading", f"{T['P0_kW'] + T['P_k_kW']:.1f} kW, {math.sqrt(T['P0_kW'] / T['P_k_kW']):.3f}")
kv("drop at full load pf 0.85, at evening", f"{100 * m.tr_regulation(ur, ux, 1, .85):.2f}, {100 * m.tr_regulation(ur, ux, b, Pt / St):.2f} %")
write_csv("diagrams/data/ch52-xfmr.csv", ["b", "p0", "cu", "eta"],
          [[x / 100, T["P0_kW"], (x / 100) ** 2 * T["P_k_kW"], 100 * m.tr_efficiency(T["S_kVA"], T["P0_kW"], T["P_k_kW"], x / 100, .9)] for x in range(2, 121, 2)])
r.line("e-cable: 2 fans, 35 mm2, 120 m")
cb = n.EV["cable"]; A = cb["S_mm2"]; Lm = cb["L_m"]
I = 2 * S * 1e3 / m.SQRT3 / 400
r20, r70, r90 = (m.cable_R_per_km(A, x) for x in (20., 70., 90.))
kv("I; R at 20, 70, 90 C", f"{I:.1f} A; {r20:.4f}, {r70:.4f}, {r90:.4f} ohm/km")
Rk, Xk = r70 * Lm / 1e3, c.CAB["x_ohm_km"] * Lm / 1e3
kv("R, X of the cable", f"{Rk * 1e3:.1f}, {Xk * 1e3:.1f} mohm")
kv("drop running", f"{m.SQRT3 * I * (Rk * .85 + Xk * math.sqrt(1 - .85 ** 2)):.2f} V, {m.voltage_drop_pct(I, Lm / 1e3, r70, .08, .85, 400):.2f} %")
kv("heater of the same kW, fan", f"{P * 1e3 / m.SQRT3 / 400:.1f} / {S * 1e3 / m.SQRT3 / 400:.1f} A")
Is = c.MOT["lr_multiple"] * n.FAN_PLATE / .85 * 1e3 / m.SQRT3 / 400
kv("one fan starting", f"{Is:.0f} A, drop {m.voltage_drop_pct(Is, Lm / 1e3, r70, .08, .3, 400):.2f} %")
kv("drop if pf 0.85 were used", m.voltage_drop_pct(Is, Lm / 1e3, r70, .08, .85, 400), ".2f", "%")
q = 3 * I * I * r70 / 1e3
kv("heat per metre, total", f"{q:.2f} W/m, {q * Lm / 1e3:.2f} kW")
kv("ampacity, K = 1 K m/W, 30 to 90 C", m.ampacity(A, 90., 30., 1.0), ".0f", "A")
kv("same at 45 C ambient", m.ampacity(A, 90., 45., 1.0), ".0f", "A")
kv("ampacity 70 mm2", m.ampacity(70., 90., 30., 1.0), ".0f", "A")
kv("drop, 70 mm2", m.voltage_drop_pct(I, Lm / 1e3, m.cable_R_per_km(70., 70.), .08, .85, 400), ".2f", "%")
kv("heat per metre with R at 40 C", 3 * I * I * m.cable_R_per_km(A, 40.) / 1e3, ".1f", "W/m")
kv("conductor temperature at I", 30 + 3 * I * I * r70 / 1e3, ".0f", "C (R at 70 C)")
r.line("e-sc")
g = c.GRID
Zt = T["u_k"] * 400 ** 2 / (T["S_kVA"] * 1e3); Zg = 400 ** 2 / (g["S_sc_mv_MVA"] * 1e6)
Vp = 400 / m.SQRT3
kv("Z grid, transformer", f"{Zg * 1e3:.2f}, {Zt * 1e3:.2f} mohm")
kv("current, magnitudes added, c = 1.00", Vp / (Zg + Zt) / 1e3, ".1f", "kA")
z = m.sc_impedance_pu(1e6, 250e6, 10., 1.6e6, T["u_k"], ur) * .16
kv("vector Z, I c = 1.00 / 1.05", f"{abs(z) * 1e3:.2f} mohm, {Vp / abs(z) / 1e3:.2f} / {1.05 * Vp / abs(z) / 1e3:.2f} kA")
zc = complex(r20 * Lm / 1e6 * 1e0, 0) * 1e0
zc = complex(r20 * Lm / 1e3, Xk)
kv("cable 120 m cold", f"{abs(zc) * 1e3:.1f} mohm")
kv("current at its end, c = 1.00", Vp / abs(z + zc) / 1e3, ".2f", "kA")
Zd = c.DSL["Xd2_pu"] * 400 ** 2 / (n.S_G * 1e3)
kv("diesel X, current, ratio", f"{Zd * 1e3:.0f} mohm, {Vp / Zd / 1e3:.2f} kA, {Vp / abs(z) / (Vp / Zd):.1f}")
kv("end of cable on diesel", Vp / abs(complex(0, Zd) + zc) / 1e3, ".2f", "kA")
kap = m.peak_factor(z.real / z.imag)
kv("kappa, peak c = 1.00 / 1.05", f"{kap:.3f}, {kap * math.sqrt(2) * Vp / abs(z) / 1e3:.1f} / {kap * math.sqrt(2) * 1.05 * Vp / abs(z) / 1e3:.1f} kA")
Ie = Vp / abs(z + zc)
kv("35 mm2: seconds from 90 to 250 C", (143 * A / Ie) ** 2, ".1f", "s")
kv("35 mm2 at the bus current", (143 * A / (Vp / abs(z))) ** 2, ".3f", "s")
kv("normal evening current / fault", f"{265.0:.0f} A, {Vp / abs(z) / 265:.0f} x")
r.line("e-earth")
kv("body alone 1000 ohm, 230 V", 230.0, ".0f", "mA")
kv("earth rod 33.5 + 5 ohm: I, frame", f"{230 / 38.5:.1f} A, {230 / 38.5 * 33.5:.0f} V, body {230 / 38.5 * 33.5:.0f} mA")
Rpe = r20 * Lm / 1e3
kv("35 mm2 return, 120 m: loop, I, frame", f"{2 * Rpe * 1e3:.0f} mohm, {Vp / abs(z + 2 * zc) / 1e3:.2f} kA, {Vp * abs(zc) / abs(z + 2 * zc):.0f} V")
kv("frame current / earth-only current", Vp / abs(z + 2 * zc) / (230 / 38.5), ".0f")
kv("the same loop on the diesel, first instant", Vp / abs(complex(0, Zd) + 2 * zc) / 1e3, ".2f", "kA")
r.line("depth of the dip at the bus: grid / diesel (g-pq)")
zf = z + zc * .75
kv("fault at 3/4 of the fan cable, grid: I, bus", f"{Vp / abs(zf) / 1e3:.2f} kA, {100 * abs(zc * .75) / abs(zf):.0f} %")
kv("fault at the cable end: bus grid, diesel", f"{100 * abs(zc) / abs(z + zc):.0f}, {100 * abs(zc) / abs(complex(0, Zd) + zc):.0f} %")
x = next(k for k in range(1, 1200) if abs(zc * k / 1200) / abs(z + zc * k / 1200) > 400 / 560)
kv("length below which the bus is under 400/560", x / 10, ".0f", "m")
r.line("f-batt / f-ups")
B, U = c.BAT, c.UPS
Pd = n.BATT_AC / U["eta_inv"]; Ve = B["n_cells"] * B["V_cell_end"]; Ib = Pd * 1e3 / Ve
kv("AC side, DC, at battery", f"{n.BATT_AC:.1f}, {n.BATT_DC:.1f}, {Pd:.2f} kW")
kv("I at end", Ib, ".2f", "A")
for t in (.25, .5, 1., 2., 4.):
    kv(f"  {t} h: I t, Peukert", f"{Ib * t:.1f}, {m.peukert_capacity_Ah(Ib, t):.1f} Ah")
kv("k = 1.15 at 2 h", m.peukert_capacity_Ah(Ib, 2., 10., 1.15), ".1f", "Ah")
kv("design", m.peukert_capacity_Ah(Ib, 2.) * 1.25 * 1.1, ".1f", "Ah")
P2 = (n.BATT_AC - n.BY["scanner"]["P"]) / U["eta_inv"]
kv("after the scanners stop", f"{P2:.2f} kW, energy {Pd * .5 + P2 * 1.5:.1f} against {Pd * 2:.1f} kWh")
I2 = P2 * 1e3 / Ve
big, parts = m.sections_capacity([(Ib, .5), (I2, 1.5)])
kv("sections, 79.4 A 0.5 h then", f"{I2:.1f} A 1.5 h: {parts[0]:.1f}, {parts[1]:.1f} Ah")
kv("  terms of section 2", f"{m.peukert_capacity_Ah(Ib, 2.):.1f} - {m.peukert_capacity_Ah(Ib - I2, 1.5):.1f}")
kx = B["peukert_k"]
kv("sections, sum of I^k t taken directly", (Ib ** kx * .5 + I2 ** kx * 1.5) / (B["H_rate_h"]) * 1.0, ".1f", "A^k h / H")
kv("  ten-hour capacity from it", B["H_rate_h"] * ((Ib ** kx * .5 + I2 ** kx * 1.5) / B["H_rate_h"]) ** (1 / kx), ".1f", "Ah")
s1 = 7.2 / .95
Sm = sum(n.BY[k]["P"] / n.BY[k]["pf"] for k in ("it_comms", "cyc_control", "scanner"))
kv("peak kVA: second scanner idle / at its mean", f"{Sm - 2 * s1 + 90:.2f} / {Sm - s1 + 90:.2f}")
kv("battery current in the 3 s", (Sm - 2 * s1 + 90) * .95 / U["eta_inv"] * 1e3 / Ve, ".0f", "A")
kv("10 s of energy", f"{(Pd + n.BATT_DC) * 10:.0f} kJ, {(Pd + n.BATT_DC) * 10 / 3600:.3f} kWh, {10 / 7200 * 100:.2f} % of 2 h")
Pr = 120 * .9; x = n.BATT_AC / Pr
los = (U["p0_frac"] + U["a_loss"] * x + U["k_loss"] * x * x) * Pr
kv("UPS loading, loss, efficiency", f"{x:.3f}, {los:.2f} kW, {100 * n.BATT_AC / (n.BATT_AC + los):.1f} %")
kv("UPS heat a year", los * 8.76, ".1f", "MWh")
write_csv("diagrams/data/ch52-ups.csv", ["x", "eta"], [[k / 100, 100 * m.ups_efficiency(k / 100)] for k in range(3, 101)])
r.line("g-harm")
six = lambda t, hs: sum(s * math.sin(h * t) / h for h, s in hs)
H1, H2, H3 = [(1, 1)], [(1, 1), (5, -1), (7, -1)], [(1, 1), (5, -1), (7, -1), (11, 1), (13, 1), (17, -1), (19, -1)]
write_csv("diagrams/data/ch52-sum.csv", ["deg", "one", "three", "seven", "step"],
          [[a, six(math.radians(a), H1), six(math.radians(a), H2), six(math.radians(a), H3),
            float(m.six_pulse_current(math.radians(a) + 0.0, 1.0)) * math.pi / 2 / math.sqrt(3)] for a in range(0, 361, 2)])
kv("rms of 1, 1/5, 1/7", math.sqrt(1 + 1 / 25 + 1 / 49), ".4f")
kv("THD of these, of 1/h to 13", f"{math.sqrt(1 / 25 + 1 / 49) * 100:.1f}, {math.sqrt(sum(1 / h ** 2 for h in (5, 7, 11, 13))) * 100:.1f} %")
Xs = z.imag; I1 = 41.0
kv("one harmonic voltage, grid", f"{Xs * I1:.3f} V, {100 * Xs * I1 / Vp:.3f} %")
nh = [h for h in range(5, 50) if h % 6 in (1, 5)]
kv("orders to 49, to 25", f"{len(nh)}, {len([h for h in nh if h <= 25])}")
kv("sum to 49: grid, diesel; to 25: diesel", f"{math.sqrt(len(nh)) * 100 * Xs * I1 / Vp:.2f}, {math.sqrt(len(nh)) * 100 * Zd * I1 / Vp:.1f}; {math.sqrt(8) * 100 * Zd * I1 / Vp:.1f} %")
kv("neutral, third 40 % of 20 A", 3 * .4 * 20, ".0f", "A")
r.line("i-timeline")
f = n.EV
Td = f["fridge_mass_kg"] * 4180 * (f["fridge_T_C"][1] - f["fridge_T_C"][0]) / f["fridge_leak_W"]
kv("fridge", f"{f['fridge_mass_kg'] * 4.18 * 3:.0f} kJ, {Td:.0f} s = {Td / 60:.0f} min")
for t in (4, 10, 15):
    w = 1 / (1 + t / f["fan_tau_s"]); kv(f"  fan speed share, pressure share at {t} s", f"{w:.2f}, {w * w:.2f}")
kv("works / dark in the first 10 s", f"{n.BATT_AC + n.BATT_DC:.1f} / {Pt - n.BATT_AC - n.BATT_DC:.1f} kW, {100 * (n.BATT_AC + n.BATT_DC) / Pt:.0f} %")
kv("fuel for 12 h", Pt * 12 * .27, ".0f", "L")
kv("fuel for 1000 L", 1000 / (Pt * .27), ".1f", "h")
r.line("c-pu: everything on 250 kVA")
zt, zg, zd = T["u_k"] * 250 / 1600, .25 / 250, c.DSL["Xd2_pu"]
kv("grid, transformer, diesel", f"{zg:.4f}, {zt:.5f}, {zd:.2f}; base {250e3 / m.SQRT3 / 400:.1f} A")
kv("times base: grid side / diesel", f"{1 / (zg + zt):.1f} / {1 / zd:.2f}")
r.line("g-harm, g-pq on the diesel")
kv("source reactance ratio", Zd / z.imag, ".2f")
kv("voltage distortion, grid / diesel", f"0.465 / {0.465 * Zd / z.imag:.1f} %")
kv("pulse 90 kVA, grid / diesel", f"{9e3 / (90 + 24100):.2f} / {9e3 / (90 + n.S_G / .15):.1f} %")
r.line("i-shed: only 100 kW left while 166 kW is carried")
kv("first slope for 50 kW", -50 * 50 / (2 * n.E0), ".1f", "Hz/s")
kv("deficit", 66.0, ".0f", "kW")
for ff in (49.0, 47.5, 45.0):
    kv(f"  time to {ff} Hz: 66, 15 kW", f"{n.E0 * (1 - (ff / 50) ** 2) / 66:.2f}, {n.E0 * (1 - (ff / 50) ** 2) / 15:.2f} s")
kv("  drop 83 kW after 0.3 s: lowest", 50 * math.sqrt(1 - 66 * .3 / 250), ".2f", "Hz")
kv("  back after", 66 * .3 / 17, ".2f", "s")
write_csv("diagrams/data/ch52-shed.csv", ["t", "f0", "f1"],
          [[t / 50, 50 * math.sqrt(max(1 - 66 * t / 50 / 250, 0)),
            50 * math.sqrt(1 - (66 * t / 50 if t / 50 < .3 else max(66 * .3 - 17 * (t / 50 - .3), 0)) / 250)] for t in range(0, 101)])
r.save(c.out("l_hand"))
