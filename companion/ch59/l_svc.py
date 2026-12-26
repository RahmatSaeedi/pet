r"""Lessons f1-f2 and g1-g2: services (electrical load, heat to water and to air) and the interlock
architecture (probability of an unprotected entry, by architecture)."""
import math

import common as c
import model as m

r = c.Report()
# [start: power]
S = c.SVC
P_in = S["magnet_kW"] + S["rf_kW"] + S["ionsource_vacuum_kW"] + S["aux_kW"]
beam_W = c.ho(28, "beam.power_total_two_beams")
r.kv("sum of the four classroom loads", P_in, ".2f", "kW")
r.kv("beam power on both targets (Chapter 28 key)", beam_W / 1e3, ".3f", "kW")
r.kv("beam power as share of the input", beam_W / 1e3 / P_in * 100, ".2f", "%")
P_w = S["to_water_share"] * P_in
# beam power ends as heat in target water and body
P_a = P_in - P_w - beam_W / 1e3 * 0
r.kv("heat to the cooling water (teaching share)", P_w, ".2f", "kW")
r.kv("heat left to the vault air", P_in - P_w, ".2f", "kW")
Qw = m.water_flow_L_min(P_w, S["cool_dT_K"], S["c_p_J_kgK"], S["rho_kg_m3"])
r.kv("cooling-water flow for the stated dT", Qw, ".2f", "L/min")
r.kv("  dT used", S["cool_dT_K"], ".1f", "K")
for dT in (3.0, 5.0, 8.0, 10.0):
    r.kv(f"  flow at dT = {dT:g} K",
         m.water_flow_L_min(P_w, dT, S["c_p_J_kgK"], S["rho_kg_m3"]), ".2f",
         "L/min")
# the beam heat and the target loop: Chapter 29 holds the target heat; this
# chapter only sums
r.kv("beam power per target, Chapter 28 key (18 MeV x 50 uA)",
     c.ho(28, "beam.power_18MeV_50uA"), ".1f", "W")
# vault air heat load and the air flow that carries it at a stated rise
# (sensible heat)
# textbook values quoted for arithmetic only
cp_air, rho_air = 1005.0, 1.2
dTa = 5.0
Qa = (P_in - P_w) * 1000.0 / (rho_air * cp_air * dTa) * 3600.0       # m3/h
V = 1.0
a, b, hz = [float(x) for x in c.VAULT["interior_m"]]
V = a * b * hz
r.kv("vault air flow that removes the heat at a 5 K rise", Qa, ".1f", "m3/h")
r.kv("  as air changes of the vault volume", Qa / V, ".2f", "1/h")
r.kv("  Ar-41 consequence: share exhausted at that ACH",
     (Qa / V / 3600) / (c.lam_half("Ar-41") + Qa / V / 3600), ".4f")
# the same vault if its heat were carried OUT of the building as exhaust: Ar-41
# consequence, both flows
P_ar = c.ho(32, "ar41.production_rate.vault_air")
lam_ar = c.lam_half("Ar-41")
for label, ach in ((f"base exhaust, {c.EXH['ach_base_per_h']:g} per hour", c.EXH["ach_base_per_h"]),
                   ("heat-removal flow as exhaust", Qa / V)):
    lv_ = ach / 3600.0
    A_ = P_ar * lam_ar / (lam_ar + lv_)
    r.kv(f"Ar-41 room activity, {label}", A_, ".3e", "Bq")
    r.kv(f"  atoms exhausted per second, {label}", P_ar * lv_ / (lam_ar + lv_),
         ".3e", "1/s")
r.kv("room activity ratio (heat flow as exhaust / base)",
     (lam_ar + c.EXH["ach_base_per_h"] / 3600.0) / (lam_ar + Qa / V / 3600.0),
     ".4f")
_k_h = c.EXH["ach_base_per_h"] / 3600.0
r.kv("exhausted-atom ratio (heat flow as exhaust / base)",
     (Qa / V / 3600.0 / (lam_ar + Qa / V / 3600.0))
     / (_k_h / (lam_ar + _k_h)), ".4f")
# annual energy and the beam-on duty
hrs = float(c.ACT["hours_per_year"])
r.kv("annual electrical energy at full load, beam hours only", P_in * hrs,
     ".0f", "kWh")
# ---- the table of IAEA TRS 471 (2009), a typical PET cyclotron of about 17 MeV: 80 kW to water at 200 L/min, 20 kW to the room air
r.kv("published: water temperature rise for 80 kW at 200 L/min", 80e3 / (200 / 60e3 * S["rho_kg_m3"] * S["c_p_J_kgK"]), ".2f", "K")
r.kv("published: share of heat to the water, 80 of 100 kW", 0.8, ".2f")
r.kv("published: air flow for 20 kW at a 10 K rise", 20e3 / (rho_air * cp_air * 10.0) * 3600.0, ".0f", "m3/h")
r.kv("heat per m3 and kelvin, water over air", S["rho_kg_m3"] * S["c_p_J_kgK"] / (rho_air * cp_air), ".0f", "")
r.kv("volume flow of air over water, same rise", Qa * 1000 / 60 / Qw, ".1f", "")
c.save_values("svc", dict(Pw=P_w, Pa=P_in - P_w, Qw=Qw, Qa=Qa, ach=Qa / V, cap=S["rho_kg_m3"] * S["c_p_J_kgK"] / (rho_air * cp_air), ratio=Qa * 1000 / 60 / Qw))
# [end: power]
r.save(c.out("l_svc"))
r = c.Report()
# ---- interlock architecture
# [start: entry]
p, beta = c.ILK["p_channel"], c.ILK["beta"]
dem, texp = c.ILK["demands_per_year"], c.ILK["exposure_s"]
rate = c.M34.vault_dose_rate_mSv_h(c.Q_WALL, c.SRC34["h_pSv_cm2"],
                                   c.SRC34["r_in_m"], 0.0,
                                   c.SRC34["lambda_cm"], outside_m=0.0)
r.kv("dose rate at r_in, Chapter 34's source and function", rate, ".2f",
     "mSv/h")
r.kv("dose of one unprotected entry of the stated duration",
     rate * texp / 3600.0, ".4f", "mSv")
t_a32 = c.wall_cm()
rate_out = c.M34.vault_dose_rate_mSv_h(c.Q_WALL,
                                       c.SRC34["h_pSv_cm2"], c.SRC34["r_in_m"],
                                       t_a32, c.SRC34["lambda_cm"])
r.kv("wall for zone a (Chapter 34)", t_a32,
     ".2f", "cm")
r.kv("dose rate at the outer face of that wall", rate_out, ".4e", "mSv/h")
r.kv("inside / outside dose-rate ratio", rate / rate_out, ".4e")
r.kv("  decades between inside and outside", math.log10(rate / rate_out),
     ".3f")
r.kv("one entry as a multiple of the zone a annual goal",
     rate * texp / 3600.0 / c.GOALS["p_zone_a_mSv_per_a"], ".2f")
for t_s in (5.0, 10.0, 20.0, 40.0, 60.0):
    r.kv(f"dose of an unprotected stay of {t_s:g} s", rate * t_s / 3600.0,
         ".3f", "mSv")
# [end: entry]
r.save(c.out("l_entry"))
r = c.Report()
# [start: pfd]
# p, beta, dem, texp and rate are set in the previous lesson (block "entry")
archs = [("1oo1", m.pfd_1oo1(p)),
         ("1oo2 independent (beta = 0)", m.pfd_1oo2(p, 0.0)),
         ("1oo2 with beta", m.pfd_1oo2(p, beta)),
         ("1oo2 with beta = 0.3", m.pfd_1oo2(p, 0.3))]
rowsI = []
for name, pf in archs:
    rowsI.append((name, pf, m.events_per_year(dem, pf),
                  1.0 / m.events_per_year(dem, pf)))
r.table(["architecture", "P(fail) per demand", "events per a",
         "years per event"],
        [list(x) for x in rowsI], ["", ".4e", ".4e", ".3e"])
r.kv("beta p alone (the common-cause term)", beta * p, ".4e")
r.kv("((1-beta)p)^2 alone (independent term)", ((1 - beta) * p) ** 2, ".4e")
r.kv("common-cause share of the 1oo2 probability",
     beta * p / m.pfd_1oo2(p, beta) * 100, ".2f", "%")
r.kv("gain of 1oo2 over 1oo1 (independent)",
     m.pfd_1oo1(p) / m.pfd_1oo2(p, 0.0), ".1f")
r.kv("gain of 1oo2 over 1oo1 (with beta)", m.pfd_1oo1(p) / m.pfd_1oo2(p, beta),
     ".3f")
# proof-test interval: lam_DU from p at the stated interval, then other
# intervals
T0 = c.ILK["proof_test_months"] * 730.0                 # h
lamDU = 2.0 * p / T0
r.kv("proof-test interval", c.ILK["proof_test_months"], ".0f", "month")
r.kv("implied dangerous undetected rate lam_DU = 2p/T", lamDU, ".4e", "1/h")
for mo in (1, 3, 6, 12, 24):
    pf = m.pfd_from_rate(lamDU, mo * 730.0)
    r.kv(f"  p at a {mo:d}-month test, 1oo1", pf, ".4e")
    r.kv(f"  p(1oo2, beta) at a {mo:d}-month test", m.pfd_1oo2(pf, beta),
         ".4e")
# a series chain: door switch, key trapped, maze beam-stop - failures of
# DIFFERENT devices
chain = [p, p, p]
r.kv("three diverse devices, all must fail (independent)",
     m.pfd_series_chain(chain), ".3e")
r.kv("three devices with a common cause on the same sensor type",
     m.pfd_series_chain([beta * p + ((1 - beta) * p) ** 2, p]), ".3e")
# expected unprotected dose per year per architecture
for name, pf in archs:
    r.kv(f"expected dose per year, {name}",
         m.events_per_year(dem, pf) * rate * texp / 3600.0, ".4e", "mSv/a")
# what a smaller common-cause share buys: the lever of diversity
for b_ in (0.3, 0.1, 0.03, 0.01):
    pf_ = m.pfd_1oo2(p, b_)
    r.kv(f"1oo2 at beta = {b_:g}: p, gain over 1oo1", pf_, ".4e")
    r.kv(f"  gain over 1oo1 at beta = {b_:g}", m.pfd_1oo1(p) / pf_, ".2f")
# Monte Carlo of the same demand model: common cause with probability beta*p,
# else independent (1-beta)*p each
import numpy as np
rng = np.random.default_rng(59)
NMC = 20_000_000
cc = rng.random(NMC) < beta * p
fa = rng.random(NMC) < (1 - beta) * p
fb = rng.random(NMC) < (1 - beta) * p
both = cc | (fa & fb)
k = int(both.sum())
est = k / NMC
se = math.sqrt(est * (1 - est) / NMC)
exact = m.pfd_1oo2(p, beta)
r.kv("Monte Carlo demands (1oo2 with beta)", NMC, ".0f")
r.kv("  failures counted", k, ".0f")
r.kv("  estimate", est, ".4e")
r.kv("  standard error", se, ".2e")
r.kv("  exact (formula)", exact, ".4e")
r.kv("  (estimate - exact) / se", (est - exact) / se, ".2f")
k1 = int((rng.random(NMC) < p).sum())
r.kv("Monte Carlo 1oo1: estimate", k1 / NMC, ".4e")
r.kv("  standard error", math.sqrt(k1 / NMC * (1 - k1 / NMC) / NMC), ".2e")
# [end: pfd]
r.save(c.out("l_pfd"))
