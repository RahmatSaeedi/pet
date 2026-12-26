"""Lesson g3: Ba-140 -> La-140, the daughter that carries the photons.
Two-member chain from pure Ba-140 at t = 0 (closed forms), with the air-kerma
constants of both. Hand case for the ratio, then the time of the maximum."""
import math
import numpy as np
from scipy.optimize import minimize_scalar
import common as c

r = c.Report()
d = 86400.0
l1, l2 = c.lam("Ba-140"), c.lam("La-140")
G1, G2 = c.gamma_K("Ba-140"), c.gamma_K("La-140")
# [start: chain]
K = l2 / (l2 - l1)                          # transient-equilibrium ratio
t_max = math.log(l2 / l1) / (l2 - l1)       # time of the daughter maximum


def A_ba(t):                                 # Bq per Bq of Ba-140 at t = 0
    return math.exp(-l1 * t)


def A_la(t):
    return K * (math.exp(-l1 * t) - math.exp(-l2 * t))


def kerma(t):                                # uGy m2/(MBq h) per MBq Ba(0)
    return G1 * A_ba(t) + G2 * A_la(t)
# [end: chain]
r.kv("half-life Ba-140", c.nuc()["Ba-140"]["half_life_s"] / d, ".3f", "d")
r.kv("half-life La-140", c.nuc()["La-140"]["half_life_s"] / d, ".4f", "d")
r.kv("Gamma_K Ba-140", G1, ".4f", "uGy m2/(MBq h)")
r.kv("Gamma_K La-140", G2, ".4f", "uGy m2/(MBq h)")
r.kv("ratio of the constants La/Ba", G2 / G1, ".2f")
r.kv("transient-equilibrium ratio A_La/A_Ba", K, ".4f")
r.kv("time of the La-140 maximum", t_max / d, ".3f", "d")
r.kv("La-140 activity at the maximum", A_la(t_max), ".4f", "per Bq Ba(0)")
res = minimize_scalar(lambda t: -kerma(t), bounds=(0.5 * d, 15 * d), method="bounded",
                      options={"xatol": 1.0})
r.kv("time of the kerma maximum", res.x / d, ".3f", "d")
r.kv("kerma at its maximum", kerma(res.x), ".4f", "uGy m2/(MBq h)")
r.kv("kerma at the La-140 maximum", kerma(t_max), ".4f", "uGy m2/(MBq h)")
r.line()
rows = []
for td in (0.5, 1, 2, 4, 7, 10, 15, 30, 60):
    t = td * d
    rows.append([td, A_ba(t), A_la(t), A_la(t) / A_ba(t),
                 G2 * A_la(t) / kerma(t)])
r.table(["t d", "A_Ba", "A_La", "La/Ba", "La kerma share"], rows,
        [".1f", ".4f", ".4f", ".4f", ".4f"])
r.line()
r.line("activity per Bq of Ba-140 at t = 0; share = La part of the kerma")
r.kv("La-140 alone decaying (no feeding), 30 d", math.exp(-l2 * 30 * d), ".3e")
r.kv("La-140 with feeding, 30 d", A_la(30 * d), ".4f")
r.kv("ratio fed / free", A_la(30 * d) / math.exp(-l2 * 30 * d), ".1f")
r.save(c.out("l_g3_chain"))
