"""Lesson f3: Ar-41 in the hall air: production minus decay minus air change.
Production rate from lesson d4 (cross-section integrated model)."""
import math
import common as c

r = c.Report()
P = c.printed("companion/ch32/expected/l_d4_offaxis.txt",
              "Ar-41 per s, cross-section integrated")
hall = c.reg("hall_air")
V = float(hall["volume_m3"]) * 1e6                       # cm3
lam = c.lam("Ar-41")
G = c.gamma_K("Ar-41")
# [start: hall]


def steady(P, lam, nu):                  # Bq at steady state
    return P * lam / (lam + nu)


def approach(P, lam, nu, t):             # Bq after t, clean air
    return steady(P, lam, nu) * (1.0 - math.exp(-(lam + nu) * t))
# [end: hall]


r.kv("production (lesson d4)", P, ".4e", "1/s")
r.kv("Ar-41 half-life", c.nuc()["Ar-41"]["half_life_s"] / 60, ".2f", "min")
r.kv("decay constant", lam * 3600, ".4f", "1/h")
r.kv("hall volume (A-629)", V / 1e6, ".0f", "m3")
r.line()
rows = []
for ach in hall["air_changes_per_h"]:
    nu = ach / 3600.0
    A = steady(P, lam, nu)
    rows.append([ach, 1.0 / (lam + nu) / 3600.0, A, A / V * 1e6,
                 A / (P)])
r.table(["ACH 1/h", "tau h", "A_ss Bq", "C_ss Bq/m3", "A/P"], rows,
        [".1f", ".3f", ".3e", ".3e", ".3f"])
r.line()
r.line("C_ss = A_ss / V in Bq/m3; tau = 1/(lam + nu); A/P is lam/(lam+nu)")
nu = 1.0 / 3600.0
r.kv("approach to steady, 1 ACH: after 1 h", approach(P, lam, nu, 3600) / steady(P, lam, nu), ".4f")
r.kv("approach to steady, 1 ACH: after 3 h", approach(P, lam, nu, 10800) / steady(P, lam, nu), ".4f")
r.kv("removal share by decay at 1 ACH", lam / (lam + nu), ".4f")
r.kv("removal share by air change at 1 ACH", nu / (lam + nu), ".4f")
r.kv("Gamma_K Ar-41", G, ".4f", "uGy m2/(MBq h)")
r.save(c.out("l_f3_hall"))
