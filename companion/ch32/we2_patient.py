"""WE 32-2: dose rate near a PET patient after uptake; two routes."""
import math
import common as c
import model as m
from homayoun import data

r = c.Report()
A0 = float(data.reg("fdg.admin_activity_MBq"))
lam = c.lam("F-18") * 60.0                    # 1/min
G = c.gamma_K("F-18")
mu_w = c.printed_col("companion/ch02/expected/photons.txt", "water", 3)
pt = c.reg("patient")
Rt = float(pt["torso_radius_cm"])
up, vf = float(pt["uptake_min"]), float(pt["void_fraction_at_uptake"])
Tesc = m.uniform_cylinder_escape(mu_w, Rt)
Gp = float(c.reg("comparator_tg108"))
A_up = A0 * math.exp(-lam * up) * (1 - vf)
r.kv("A at the end of uptake", A_up, ".2f", "MBq")
r.line()
rows = []
for d in (0.5, 1.0, 2.0, 3.0):
    rows.append([d, A_up * G * Tesc / d ** 2, A_up * Gp / d ** 2, A_up * G / d ** 2])
r.table(["d m", "route A uGy/h", "route B uSv/h", "bare uGy/h"], rows, [".1f", ".2f", ".2f", ".2f"])
r.line("A: Gamma_K x uncollided escape fraction; B: published constant;")
r.line("bare: no body. Point-source inverse square, valid for d >> torso size")
r.line()
# integral over the uptake hour: exact for A0 e^{-lam t} (1 - vf t/up)
lh = lam * 60.0                                  # 1/h
Th = up / 60.0                                   # h
# [start: integral]
I_decay = A0 * (1 - math.exp(-lh * Th)) / lh
I_t = A0 * (1 - math.exp(-lh * Th) * (1 + lh * Th)) / lh ** 2
I_void = I_decay - vf / Th * I_t
# [end: integral]
r.kv("time-integrated activity over uptake, no voiding", I_decay, ".2f", "MBq h")
r.kv("  with the linear voiding ramp (exact)", I_void, ".2f", "MBq h")
r.kv("  rough: no-voiding x (1 - vf/2)", I_decay * (1 - vf * 0.5), ".2f", "MBq h")
r.kv("route A integrated kerma at 1 m", I_void * G * Tesc, ".2f", "uGy")
r.kv("route B integrated at 1 m", I_void * Gp, ".2f", "uSv")
r.kv("B / A", Gp / (G * Tesc), ".3f")
mc = c.load(32, "l_patient_mc").result()[f"{Rt:g}"]
r.kv("all photons, 1 m from the axis (Monte Carlo ratio)", mc["near_all"], ".3f")
r.kv("integrated kerma at 1 m, all photons", I_void * G * mc["near_all"], ".2f", "uGy")
r.kv("nine patients, same chair, route A", 9 * I_void * G * Tesc, ".1f", "uGy")
r.save(c.out("we2_patient"))
