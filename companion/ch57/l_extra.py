r"""Numbers added in the second round of Chapter 57 (reviews of 2026-12-24), one block per lesson.  Raw strings only."""
import json
import math
import os
import textwrap

import numpy as np

import common as c
import data57 as d57
import model as m
import wall_scatter as WS
from homayoun.report import ROOT, Report

mu, mg, mu0 = c.mu_total("lead"), c.mu_total("lead_glass"), c.mu_nocoh("lead")
r = Report()
V = {}


def ln(s):
    for q in textwrap.wrap(s, 76, initial_indent="  " if s.startswith("  ") else "", subsequent_indent="      "):
        r.line(q)


def kv(k, lab, v, f=".3f", u=""):
    V[k] = v
    r.kv(lab, v, f, u)


ln("c-kinds: lead per doubling, activity without a wall")
kI, _ = c.weights("I-131")
T = m.required_T(c.P_T, c.BATCH_GBQ["I-131"] * 1000, c.GK("I-131"), c.D_OP)
x0 = m.thickness_for(T, kI, mu)
slope = lambda x: sum(w * mu(E) * math.exp(-mu(E) * x) for E, w in kI) / m.transmission(kI, mu, x)
kv("dbl_F", "F-18, doubling", 10 * math.log(2) / mu(0.511), ".2f", "mm")
kv("dbl_I", "I-131, doubling behind the wall", 10 * (m.thickness_for(T / 2, kI, mu) - x0), ".2f", "mm")
kv("dbl_I_tail", "I-131, doubling at the last line", 10 * math.log(2) / min(mu(E) for E, _ in kI), ".2f", "mm")
kv("F_nowall", "F-18 that needs no wall", c.P_T * c.D_OP ** 2 / c.GK("F-18"), ".1f", "MBq")

ln("d-wall: lines with lead and glass; sum by hand; steps of ten; from B to millimetres")
big = [(E, w) for E, w in kI if w > 0.003]
r.table(["keV", "share", "lead 1/cm", "glass 1/cm"], [[1000 * E, w, mu(E), mg(E)] for E, w in big], [".0f", ".3f", ".2f", ".3f"])
kv("big_sum", "sum of these shares", sum(w for _, w in big), ".3f")
kv("big_lead", "lead with these lines", 10 * m.thickness_for(T, big, mu), ".2f", "mm")
kv("big_glass", "glass with these lines", 10 * m.thickness_for(T, big, mg), ".2f", "mm")
h3 = [(w * math.exp(-mu(E) * 2.8)) for E, w in big if round(1000 * E) in (364, 637, 723)]
ln("  at 28 mm: 364, 637, 723 keV " + ", ".join(f"{q:.5f}" for q in h3) + f"; sum {sum(h3):.5f}; target {T:.5f}")
xs = [0.0] + [m.thickness_for(10.0 ** -k, kI, mu) for k in range(1, 7)]
ln("  lead for each factor of ten: " + ", ".join(f"{10 * (b - a):.1f}" for a, b in zip(xs, xs[1:])) + f"; limit {10 * math.log(10) / min(mu(E) for E, _ in kI):.1f} mm")
w3 = WS.walls()["I-131"]
Bm = WS.T_scatter(kI, w3["scatter"]) / m.transmission(kI, mu0, w3["scatter"] / 10)
s0 = lambda x: sum(w * mu0(E) * math.exp(-mu0(E) * x) for E, w in kI) / m.transmission(kI, mu0, x)
kv("B_all", "B of all lines at the wall with scatter", Bm)
kv("B_add", "ln B / slope there", 10 * math.log(Bm) / s0(w3["scatter"] / 10), ".2f", "mm")
kv("B_true", "added by scatter alone", w3["scatter"] - w3["nocoh"], ".2f", "mm")
kv("B_wrong", "ln B / mu of 364 keV", 10 * math.log(Bm) / mu0(0.364489), ".2f", "mm")
for n in ("I-131", "F-18"):
    q = WS.walls()[n]
    ln(f"  {n}: coherent {q['nocoh'] - q['narrow']:.2f} mm, build-up {q['scatter'] - q['nocoh']:.2f} mm")
E, W_ = sum(E * w for E, w in kI) / sum(w for _, w in kI), 0
kv("mu_mean", "mean energy keV", 1000 * E, ".0f")
kv("mu_mean_v", "mu at the mean energy", mu(E), ".2f", "1/cm")

ln("walls with the printed build-up factors of NUREG/CR-5740 (lead, 0.5 and 1 MeV)")
for n in ("I-131", "F-18"):
    a, b = d57.wall(n), WS.walls()[n]["scatter"]
    V["nureg_" + n], V["own_" + n] = a, b
    ln(f"  {n}: table {a:.2f} mm, own Monte Carlo {b:.2f} mm")

ln("d-box: ring load of three shells of equal narrow-beam transmission")
W, D, H = c.BOX["inner_W_m"], c.BOX["inner_D_m"], c.BOX["inner_H_m"]
for k in ("lead", "iron", "concrete"):
    t = m.thickness_for(T, kI, c.mu_total(k)) / 100
    ring = (W + 2 * t) * (D + 2 * t) - W * D
    V["ring_" + k] = m.shell_mass_kg(W, D, H, 100 * t, c.RHO[k]) * 9.80665 / ring / 1000
    ln(f"  {k}: {1000 * t:.0f} mm, ring {ring:.3f} m2, {V['ring_' + k]:.0f} kPa")
kv("ring35", "ring area at 35 mm", 1.07 * 0.87 - 0.8, ".3f", "m2")

ln("e-window: glass against lead")
kv("compton", "Compton share of mu in lead at 637 keV", float(c.MED["lead"].mu(0.637, "incoh")) / mu(0.637), ".2f")
kv("pbshare", "lead in the glass by weight", c.data.nuclear()["photon33"]["media"]["lead_glass"]["mass_fraction_by_Z"][82] if "photon33" in c.data.nuclear() else 0.751938, ".3f")
for e in (0.5, 0.7, 1.0):
    ln(f"  eye at {e} m: {m.window_view_half_angle_deg(0.6, 0.056107, e):.1f} deg")

ln("e-manip: one arm at the quarter, share of the floor against length")
for R_ in (0.6, 0.8, 0.9, 1.0, 1.05, 1.1, 1.13, 1.14):
    ln(f"  {R_:.2f} m: {100 * m.reach_fraction(W, D, c.MAN['wall_mm'] / 1000, R_, [0.25 * W]):.1f} %, load at that length {5 * 0.6 / R_:.2f} kg")

ln("e-glove: hole of 1 mm2")
p_lab = c.ho(51, "network.p_lab_Pa")
v, q = m.inflow_through_hole(c.P_CELL_PA - p_lab, 1e-6)
kv("dp_lab", "cell below the laboratory", p_lab - c.P_CELL_PA, ".2f", "Pa")
kv("v_glove", "speed", v, ".2f", "m/s")
kv("q_glove", "flow with Cd 0.6", q * 3.6e6, ".2f", "L/h")
kv("median", "median life for a mean of 50 months", 50 * math.log(2), ".1f", "months")

ln("f-leak")
CA = c.CAIR
C = m.leak_coeff(CA["leak_pct_per_h_at_test"], CA["V_m3"], CA["test_dp_Pa"], c.N_LEAK)
kap, n = c.P_ATM * C / CA["V_m3"], c.N_LEAK
t80 = m.decay_time_to(100, 80, kap, n)
kv("t80", "time from 100 to 80 Pa", t80, ".1f", "s")
lost = 720 * 20 / c.P_ATM
ln(f"  air lost {lost:.4f} L; {lost * 3600 / 190:.3f} L/h; {100 * lost * 3600 / 190 / 720:.3f} %/h; at 100 Pa {100 * lost * 3600 / 190 / 720 * (100 / 90) ** n:.3f} %/h")
kv("t_end", "time to zero", 100 ** (1 - n) / ((1 - n) * kap) / 60, ".1f", "min")
t50 = m.decay_time_to(100, 50, kap, n)
pa = lambda t: (100 ** (1 - n) - (1 - n) * kap * t) ** (1 / (1 - n))
kv("twin", "largest gap between n = 0.65 and 1, same 100 and 50 Pa", max(abs(pa(t50 * i / 400) - 100 * 0.5 ** (i / 400)) for i in range(401)), ".2f", "Pa")
kv("twin_mK", "same as temperature", 1000 * V["twin"] / (c.P_ATM / 293.15), ".1f", "mK")
kv("f250", "leak at 250 Pa over 100 Pa", 2.5 ** n, ".2f")

ln("f-exhaust, f-filter")
kv("V_eq", "volume at which both flows agree", 350 / (1206 * 5) * 3600 / 60, ".2f", "m3")
kv("P_eq", "power at which containment governs", 43.2 / 3600 * 1206 * 5, ".0f", "W")
kv("bed10", "bed after ten days of constant feed", 100 * (1 - 0.5 ** (10 / (c.T12("I-131") / 86400))), ".0f", "%")

ln("g-dpte")
TP = c.TPT
area = math.pi / 4 * (TP["door_diameter_mm"] / 10) ** 2
kv("v_in", "exhaust through the hatch opening", CA["V_m3"] * c.ACH_CELL_S / (TP["open_port_area_cm2"] * 1e-4), ".2f", "m/s")
kv("door", "door area", area, ".0f", "cm2")
kv("rim", "smear if only a rim 1 cm wide", math.pi * (TP["door_diameter_mm"] / 10 - 1) * 1.0 * TP["surface_Bq_cm2"] * TP["smear_share"], ".1f", "Bq")
hat = lambda f: 6000 * f
gap = lambda f: 60 * f
sm = area * TP["surface_Bq_cm2"] * TP["smear_share"]
for lab, fa_, fs in (("as given", 1, 1), ("air 100 times cleaner", 0.01, 1), ("smear 100 times larger", 1, 100)):
    ln(f"  {lab}: hatch {hat(fa_):.0f}, port {gap(fa_) + sm * fs:.0f}, ratio {hat(fa_) / (gap(fa_) + sm * fs):.1f}")
for f in (3, 1 / 3):
    ln(f"  air x {f:.2f}: {hat(f) / (gap(f) + sm):.0f};  smear x {f:.2f}: {6000 / (60 + sm * f):.0f}; gap x {f:.2f}: {6000 / (60 * f + sm):.0f}")
tr = [m.transmission(kI, mu, i) for i in range(4)]
ln("  iodine, each centimetre: " + ", ".join(f"{a / b:.1f}" for a, b in zip(tr, tr[1:])) + f"; limit {math.exp(min(mu(E) for E, _ in kI)):.2f}")
kv("d_eq", "distance worth of 10 mm lead from 0.3 m", 0.3 * math.sqrt(1 / tr[1]), ".2f", "m")

ln("h-access: after the vial is out")
A = c.DEC["surface_Bq_cm2"] * c.DEC["area_m2"] * 1e4 * 1e-6
dd = c.ACC["distance_m"]
Kp = m.kerma_rate(A, c.GK("I-131"), dd)
R_ = m.disc_radius(c.DEC["area_m2"])
kv("K_left_pt", "70 MBq as a point at 0.6 m", Kp, ".2f", "uGy/h")
kv("wait2_pt", "wait, point", m.wait_time_h(Kp, 5, c.T12("I-131")) / 24, ".2f", "d")
kv("K_left_disc", "70 MBq as a disc at 0.6 m", Kp * m.disc_over_point(R_, dd), ".2f", "uGy/h")
kv("wait2_disc", "wait, disc", m.wait_time_h(V["K_left_disc"], 5, c.T12("I-131")) / 24, ".2f", "d")
kv("K_steel", "after cleaning steel", Kp / c.DF_STAINLESS, ".3f", "uGy/h")
kv("pt5", "point over disc at three radii", 100 * (1 / m.disc_over_point(1, 3) - 1), ".1f", "%")
for q in ("F-18", "I-131"):
    kv("ever_" + q, f"kerma from 5 uGy/h until all has decayed, {q}", 5 / (c.LAM(q) * 3600), ".0f", "uGy")

ln("h-avail: two clocks (failures and repairs in programme hours, decay wait in calendar hours)")
RL = c.REL
wk = c.CAP["week_hours"]
tw = {q: m.wait_time_h(m.kerma_rate(2000, c.GK(q), dd), 5, c.T12(q)) for q in ("F-18", "I-131")}


def cell(mtbf, wait):
    return m.series_availability([f / (f + t + p * wait) for f, t, p in zip(mtbf, RL["mttr_h"], RL["needs_entry"])])


for q in tw:
    a1, a2 = cell(RL["mtbf_h"], tw[q] * wk / 168), cell(RL["mtbf_h"], tw[q])
    V["A_prog_" + q], V["A_cal_" + q] = a1, a2
    ln(f"  {q}: wait {tw[q]:.0f} h = {tw[q] * wk / 168:.1f} programme h; A = {a1:.4f} ({2000 * (1 - a1):.0f} h of 2000); one clock {a2:.4f} ({2000 * (1 - a2):.0f} h)")
A0 = cell(RL["mtbf_h"], 0)
kv("arm_share", "share of the manipulator in the lost hours", 100 * (36 / 3000) / sum(t / f for f, t in zip(RL["mtbf_h"], RL["mttr_h"])), ".0f", "%")
kv("two3", "two of three", m.prob_at_least(2, 3, A0), ".4f")
kv("two2", "two of two", A0 ** 2, ".3f")
w5 = (tw["I-131"] - 5 * c.T12("I-131") / 3600) * wk / 168
ln(f"  WE5, programme hours: wait {tw['I-131'] * wk / 168:.0f}, {w5:.0f}; arm twice {cell([6000, *RL['mtbf_h'][1:]], tw['I-131'] * wk / 168):.4f}; source 1/32 {cell(RL['mtbf_h'], w5):.4f}")

ln("i-cap")
for lab, a in (("no wait", A0), ("iodine wait, programme clock", V["A_prog_I-131"]), ("one clock", V["A_cal_I-131"])):
    u = wk * a * c.CAP["util_max"]
    ln(f"  {lab}: {u:.1f} h a cell, two {2 * u:.1f}; load 40.5 -> {math.ceil(40.5 / u)}, 60.75 -> {math.ceil(60.75 / u)}")
ln(f"  room left in two cells {2 * wk * A0 * 0.8 - 40.5:.1f} h = {(2 * wk * A0 * 0.8 - 40.5) / 3.5:.1f} F-18 batches")

ln("i-queue: loss of F-18 from the distribution of the wait")
CP = c.CAP
occ = [a + b for a, b in zip(CP["occupancy_h"], CP["turnaround_h"])]
ES = m.mean_service(CP["batches_per_week"], occ)
lam = sum(CP["batches_per_week"]) / wk / A0
a = lam * ES
L = c.LAM("F-18") * 3600
for k in (2, 3):
    Pw, th = m.erlang_c(k, a), k / ES - lam
    V[f"loss{k}"] = 100 * Pw * L / (th + L)
    ln(f"  {k} cells: a {a:.3f}, P(wait) {Pw:.3f}, those that wait {1 / th:.2f} h, mean {Pw / th:.2f} h; mean loss {V[f'loss{k}']:.1f} % (at the mean wait {100 * (1 - math.exp(-L * Pw / th)):.0f} %)")
ln(f"  a = 1.8: {m.erlang_c(2, 1.8) * ES / 0.2:.1f} h")
r.save(c.out("l_extra"))
with open(os.path.join(ROOT, "companion", "ch57", "expected", "extra.json"), "w", encoding="utf-8", newline="\n") as fh:
    json.dump({k: float(v) for k, v in V.items()}, fh, indent=1, sort_keys=True)
