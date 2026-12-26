"""WE 51-4: an invented clean room: steady level, class and recovery (A-1019, tag c)."""
import math

import common as c
from homayoun.report import Report

W, G = c.R("we51"), c.R("gmp")
V, ach, S = W["room_V_m3"], W["room_ach_per_h"], W["room_source_per_s"]
expo = G["class_exponent"]
r = Report()
# [start: solve]
n_s = ach / 3600.0
Q = V * n_s
C_eq = S / Q
N_class = math.log10(C_eq / (0.1 / G["D_ref_um"]) ** expo)
limit = lambda N: 10.0 ** N * (0.1 / G["D_ref_um"]) ** expo
t_rec = math.log(C_eq / limit(7)) / n_s
# second route: explicit RK4 on dC/dt = -n C from C_eq
C, t, h = C_eq, 0.0, 0.5
f = lambda C_: -n_s * C_
while C > limit(7):
    Cp = C
    k1 = f(C)
    k2 = f(C + 0.5 * h * k1)
    k3 = f(C + 0.5 * h * k2)
    k4 = f(C + h * k3)
    C += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
    t += h
# log-linear crossing inside the last step
t = t - h + h * math.log(Cp / limit(7)) / math.log(Cp / C)
# [end: solve]
r.kv("supply flow V n", Q, ".5f", "m3/s")
r.kv("time constant 1/n", 1.0 / n_s / 60.0, ".3f", "min")
r.kv("steady level S / Q", C_eq, ".4e", "1/m3")
r.kv("class number of the steady level at 0.5 um", N_class, ".4f")
r.kv("limit of class 7 at 0.5 um", limit(7), ".1f", "1/m3")
r.kv("limit of class 6 at 0.5 um", limit(6), ".1f", "1/m3")
r.kv("air changes needed to hold class 7", S / (V * limit(7)) * 3600.0, ".1f", "1/h")
r.kv("air changes needed to hold class 6", S / (V * limit(6)) * 3600.0, ".1f", "1/h")
r.kv("recovery to class 7, closed form", t_rec, ".3f", "s")
r.kv("recovery to class 7, RK4 step 0.5 s", t, ".3f", "s")
r.kv("difference, base: closed form", t / t_rec - 1.0, ".2e")
r.kv("recovery to class 7 in minutes", t_rec / 60.0, ".3f", "min")
r.kv("steady level if the room is doubled in flow", C_eq / 2.0, ".4e", "1/m3")
r.save(c.out("we4"))
c.publish(we4_Ceq=C_eq, we4_N=N_class, we4_trec=t_rec, we4_trk=t)
