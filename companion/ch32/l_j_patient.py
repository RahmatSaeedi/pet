"""Lesson j: the PET patient as a moving source (F-18, 250 MBq planning mean).
Point-source constant from the photon data; torso self-absorption from a
uniform water cylinder (uncollided photons only); activity left after uptake
with a teaching voiding fraction; comparison with the published constant."""
import math
import common as c
import model as m
from homayoun import data

r = c.Report()
A0 = float(data.reg("fdg.admin_activity_MBq"))
lam = c.lam("F-18")
G = c.gamma_K("F-18")
pt = c.reg("patient")
R = float(pt["torso_radius_cm"])
up, scan = float(pt["uptake_min"]), float(pt["scan_min"])
vf = float(pt["void_fraction_at_uptake"])
r.kv("administered activity (Ch 2, A-008)", A0, ".0f", "MBq")
r.kv("F-18 half-life (ENDF/B-VIII.0)", c.nuc()["F-18"]["half_life_s"] / 60, ".3f", "min")
r.kv("Gamma_K, point source (lesson b2)", G, ".4f", "uGy m2/(MBq h)")
r.kv("kerma at 1 m, bare point, at injection", A0 * G, ".2f", "uGy/h")
# [start: torso]
mu_w = c.printed_col("companion/ch02/expected/photons.txt",
                     "water", 3)   # 1/cm, 511 keV, Ch 2
T = m.uniform_cylinder_escape(mu_w, R)            # uncollided escape fraction
# [end: torso]
r.kv("mu water 511 keV (Ch 2)", mu_w, ".4f", "1/cm")
r.kv("torso radius (teaching)", R, ".1f", "cm")
r.kv("mu R", mu_w * R, ".3f")
r.kv("uncollided escape fraction, cylinder", T, ".4f")
r.kv("Gamma_K x escape fraction", G * T, ".4f", "uGy m2/(MBq h)")
r.kv("published patient constant (TG-108, Sv basis)", float(c.reg("comparator_tg108")), ".3f", "uSv m2/(MBq h)")
r.kv("published / (Gamma_K x escape)", float(c.reg("comparator_tg108")) / (G * T), ".3f")
# [start: bridge]
ratio = float(c.reg("comparator_tg108")) / G      # patient / bare point
# [end: bridge]
r.kv("published / Gamma_K (patient over bare point)", ratio, ".3f")
r.kv("uncollided lower bound T", T, ".4f")
r.kv("ratio above the bound by", ratio / T, ".3f")
r.kv("scattered share implied, (ratio - T)/ratio", (ratio - T) / ratio, ".3f")
r.line()
# [start: soft]
E_air, mu_air = c.air()
muen_air = m.mu_en_air(0.511, E_air, mu_air)               # cm2/g, NIST air
pa = data.nuclear()["photon_attenuation"]                  # Chapter 2, NIST water
e1, e2 = pa["energies_MeV"]
w1, w2 = pa["mu_en_rho_cm2_g"]["water"]
muen_w = w1 * (w2 / w1) ** (math.log(0.511 / e1) / math.log(e2 / e1))
f_soft = muen_w / muen_air          # soft-tissue absorbed dose per air kerma
# [end: soft]
r.kv("mu_en/rho air at 511 keV", muen_air, ".5f", "cm2/g")
r.kv("mu_en/rho water at 511 keV", muen_w, ".5f", "cm2/g")
r.kv("f = water / air (soft-tissue dose per kerma)", f_soft, ".4f")
r.kv("published, read as tissue Gy: 0.092 / f", float(c.reg("comparator_tg108")) / f_soft, ".5f", "uGy m2/(MBq h)")
r.kv("patient over bare point, 0.092 / f / Gamma_K", ratio / f_soft, ".4f")
r.kv("scattered share implied then", (ratio / f_soft - T) / (ratio / f_soft), ".3f")
r.kv("bound on any unread factor f, ratio / T", ratio / T, ".3f")
r.kv("f = water/air inside the bound (margin)", ratio / T - f_soft, ".3f")
r.line("bound on f against the torso radius (a teaching value):")
rows = [[Rr, m.uniform_cylinder_escape(mu_w, Rr), ratio / m.uniform_cylinder_escape(mu_w, Rr)]
        for Rr in (9.0, 12.0, 15.0, 20.0)]
r.table(["R cm", "T", "f_max"], rows, [".0f", ".4f", ".3f"])
r.line()
rows = []
for lab, tmin in (("injection", 0.0), ("end of uptake", up), ("mid scan", up + scan / 2),
                  ("end of scan", up + scan), ("2 h", 120.0)):
    f_dec = math.exp(-lam * tmin * 60)
    vfr = vf * min(tmin / up, 1.0) if tmin > 0 else 0.0
    A = A0 * f_dec * (1 - vfr)
    rows.append([lab, tmin, A, A * G * T, A * G])
r.table(["moment", "t min", "A MBq", "uGy/h torso", "uGy/h bare"], rows,
        ["", ".0f", ".1f", ".2f", ".2f"])
r.line("1 m from a patient; air kerma of uncollided photons; bare = no body")
# integrated kerma at 1 m during a 20-minute scan
n = 2000
tot = 0.0
for k in range(n):
    t = up + (k + 0.5) * scan / n
    A = A0 * math.exp(-lam * t * 60) * (1 - vf)
    tot += A * G * T * (scan / n) / 60.0
r.kv("integrated over the scan, 1 m", tot, ".2f", "uGy")
r.save(c.out("l_j_patient"))
