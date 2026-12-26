"""Chapter 10 (v4) lesson outputs for groups d and e: the pieces of the
hand calculations of the reflected-slab lessons.

  lesson_de_reflector.txt  reflector constants with transverse leakage
  lesson_de_match.txt      the entries of the reduced 2x2 matrix at
                           a = 6.0 cm built term by term; 4x4 vs 2x2
  lesson_de_migration.txt  one-group savings with the migration length
  lesson_de_worth.txt      reflector worth in the slab problem

Every input is a register value (tag b) or a ledger assumption (tag c).
"""
from __future__ import annotations

import math

import numpy as np

from slabcase import mats, thickness, test_halfwidth
from common import bz2, model, water, graphite
from homayoun.report import Report


def lesson_reflector():
    b = bz2()
    r = Report()
    r.line("Reflector constants with the transverse leakage D B_z^2")
    rows = []
    for m in (water(), graphite()):
        mt = model.with_transverse(m, b)
        k1, k2, sr = model.reflector_params(mt)
        rows.append([m.name, mt.Sr1, mt.Sa2, k1 * k1, k2 * k2,
                     mt.D2 * (k2 * k2 - k1 * k1), sr])
    r.table(["material", "S_R1", "Sa2", "kappa1^2", "kappa2^2", "D2 dk2",
             "s_r"],
            rows, ["s", ".4e", ".4e", ".4e", ".4e", "+.4e", "+.4f"])
    r.line("S_R1 and Sa2 include D B_z^2; D2 dk2 = D2 (kappa2^2 - kappa1^2),")
    r.line("the denominator of s_r")
    g = graphite()
    r.kv("graphite: D2 B_z^2 / Sa2", g.D2 * b / g.Sa2, ".2f")
    r.save("companion/ch10/expected/lesson_de_reflector.txt")


# [start: pieces]
def pieces(a=6.0, k=1.0):
    """Every factor of the reduced matrix entries at half-thickness a."""
    f, refl = mats()
    w, t = refl["water"], thickness()
    mu2, nu2 = model.bucklings(f, k)
    mu, nu = math.sqrt(mu2), math.sqrt(nu2)
    s_mu, s_nu = model.coupling(f, mu2), model.coupling(f, -nu2)
    k1, k2, sr = model.reflector_params(w)
    t1, t2 = math.tanh(k1 * t), math.tanh(k2 * t)
    cm, sm, tn = math.cos(mu * a), math.sin(mu * a), math.tanh(nu * a)
    return dict(f=f, w=w, mu=mu, nu=nu, s_mu=s_mu, s_nu=s_nu, k1=k1,
                k2=k2, sr=sr, t1=t1, t2=t2, cm=cm, sm=sm, tn=tn, a=a, t=t)
# [end: pieces]


def lesson_match():
    p = pieces()
    f, w = p["f"], p["w"]
    r = Report()
    r.line("Reduced matrix at a = 6.0 cm, k = 1, water 24.3 cm, term by term")
    r.kv("mu", p["mu"], ".6f", "cm^-1")
    r.kv("nu", p["nu"], ".6f", "cm^-1")
    r.kv("s_mu", p["s_mu"], ".6f")
    r.kv("s_nu", p["s_nu"], ".5f")
    r.kv("cos(mu a), sin(mu a)", f"{p['cm']:.5f}, {p['sm']:.5f}")
    r.kv("tanh(nu a)", p["tn"], ".6f")
    r.kv("t1 = tanh(kappa1 T), t2", f"{p['t1']:.6f}, {p['t2']:.6f}")
    r.line()
    a1 = f.D1 * p["mu"] * p["sm"]
    a2 = w.D1 * p["k1"] * p["cm"] / p["t1"]
    b1 = f.D1 * p["nu"] * p["tn"]
    b2 = w.D1 * p["k1"] / p["t1"]
    c1 = f.D2 * p["s_mu"] * p["mu"] * p["sm"]
    c2 = w.D2 * p["sr"] * p["k1"] * p["cm"] / p["t1"]
    c3 = w.D2 * p["k2"] * p["cm"] * (p["s_mu"] - p["sr"]) / p["t2"]
    d1 = f.D2 * p["s_nu"] * p["nu"] * p["tn"]
    d2 = w.D2 * p["sr"] * p["k1"] / p["t1"]
    d3 = w.D2 * p["k2"] * (p["s_nu"] - p["sr"]) / p["t2"]
    r.table(["entry", "term 1", "term 2", "term 3", "sum"],
            [["m11", a1, -a2, 0.0, a1 - a2],
             ["m12", -b1, -b2, 0.0, -b1 - b2],
             ["m21", c1, -c2, -c3, c1 - c2 - c3],
             ["m22", -d1, -d2, -d3, -d1 - d2 - d3]],
            ["s", "+.5f", "+.5f", "+.5f", "+.5f"])
    m = model.slab_reduced(f, w, p["a"], p["t"])
    d4 = model.slab_det(f, w, p["a"], p["t"])
    d2x = m[0, 0] * m[1, 1] - m[0, 1] * m[1, 0]
    r.kv("m11 m22", m[0, 0] * m[1, 1], "+.5e")
    r.kv("m12 m21", m[0, 1] * m[1, 0], "+.5e")
    r.kv("det (2x2)", d2x, "+.5e")
    r.kv("det (4x4)", d4, "+.5e")
    r.kv("det(4x4) / det(2x2)", d4 / d2x, ".6f")
    r.kv("t1 t2", p["t1"] * p["t2"], ".6f")
    r.save("companion/ch10/expected/lesson_de_match.txt")


def lesson_savings():
    f, refl = mats()
    w = refl["water"]
    kinf, m2 = model.kinf(f), model.lengths(f)[2]
    b = math.sqrt((kinf - 1) / m2)
    k1, k2, _ = model.reflector_params(w)
    mr = math.sqrt(1 / k1 ** 2 + 1 / k2 ** 2)
    x = f.D2 / w.D2 * b * mr
    a_bare = math.pi / (2 * math.sqrt(model.critical_buckling(f)))
    a_c = model.slab_critical_halfwidth(f, w, math.inf)
    r = Report()
    r.line("Savings of the slab problem, water, T = inf")
    r.kv("1/kappa1^2 + 1/kappa2^2", 1 / k1 ** 2 + 1 / k2 ** 2, ".3f", "cm^2")
    r.kv("M_r = sqrt of that", mr, ".4f", "cm")
    r.kv("x = (Dc/Dr) B M_r", x, ".4f")
    r.kv("arctan x", math.atan(x), ".4f", "rad")
    r.kv("delta (one group, M_r)", math.atan(x) / b, ".3f", "cm")
    r.kv("two-group: a_bare", a_bare, ".3f", "cm")
    r.kv("two-group: a_crit (T = inf)", a_c, ".3f", "cm")
    r.kv("two-group delta (T = inf)", a_bare - a_c, ".3f", "cm")
    r.save("companion/ch10/expected/lesson_de_migration.txt")
    r = Report()
    r.line("Slab a = 15 cm: reflector worth relative to the bare slab")
    a = test_halfwidth()
    kb = model.k_bare(f, (math.pi / (2 * a)) ** 2)
    r.kv("bare slab k (2a = 30 cm)", kb, ".5f")
    for name in ("water", "graphite", "Be"):
        kr = model.slab_k(f, refl[name], a, thickness())
        r.kv(f"{name} 24.3 cm: k", kr, ".5f")
        r.kv(f"{name} 24.3 cm: rho gain pcm", 1e5 * (1 / kb - 1 / kr), ".0f")
    r.save("companion/ch10/expected/lesson_de_worth.txt")


def main():
    lesson_reflector()
    lesson_match()
    lesson_savings()


if __name__ == "__main__":
    main()
