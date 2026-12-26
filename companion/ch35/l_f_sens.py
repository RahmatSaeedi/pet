"""Lesson sec-ch35-f-sens: how the ALARA optimum moves when each input
changes by a factor. Output: expected/l_f_sens.txt"""
import math
import common as c
from common import Report, m, data
import l_f_alara as la


# [start: solve]
def optimum(alpha, s0, mu, c_year):
    """Thickness, transmission and cost split at the optimum (mm, -)."""
    t = max(m.optimum_thickness(alpha, s0, mu, c_year), 0.0)
    prot = c_year * t
    dose = alpha * s0 * math.exp(-mu * t)
    return t, math.exp(-mu * t), prot, dose
# [end: solve]


def main():
    av = data.reg("ch35.alara_value")
    so = data.reg("ch35.shield_options")
    alpha = av["alpha_per_person_Sv"]
    s0 = so["persons"] * so["unshielded_mSv_per_person_a"] / 1000.0
    mu = la.MU_PER_MM
    cy = la.C_CAPITAL_PER_MM * m.crf(av["discount_rate"], av["life_years"])
    base = optimum(alpha, s0, mu, cy)
    r = Report()
    r.kv("base t* (mm)", base[0], ".4f")
    r.kv("base transmission", base[1], ".4f")
    r.kv("base protection cost", base[2], ".1f")
    r.kv("base dose cost", base[3], ".1f")
    r.kv("c/mu (closed form for the dose cost)", cy / mu, ".1f")
    r.line()
    rows = []
    for name, a, s, u, cc in (("alpha x2", 2, 1, 1, 1), ("alpha /2", .5, 1, 1, 1),
                              ("S0 x2", 1, 2, 1, 1), ("S0 /2", 1, .5, 1, 1),
                              ("c x2", 1, 1, 1, 2), ("c /2", 1, 1, 1, .5),
                              ("mu x1.5", 1, 1, 1.5, 1), ("mu /1.5", 1, 1, 1 / 1.5, 1)):
        t, b, p, d = optimum(alpha * a, s0 * s, mu * u, cy * cc)
        rows.append([name, t, t - base[0], b, p + d])
    r.table(["change", "t* (mm)", "shift (mm)", "B(t*)", "total cost"], rows,
            ["", ".4f", "+.4f", ".4f", ".1f"])
    r.line()
    r.kv("shift per e-fold of alpha (1/mu, mm)", 1.0 / mu, ".4f")
    r.kv("alpha factor for one extra mm", math.exp(mu * 1.0), ".4f")
    r.line()
    k = alpha * s0 / cy                      # alpha S0 / c in mm
    r.kv("alpha S0 / c (mm)", k, ".4f")
    r.kv("mu of the peak of t*(mu): e / (alpha S0 / c) (1/mm)", math.e / k, ".4f")
    r.kv("t* at the peak = 1/mu (mm)", k / math.e, ".4f")
    r.kv("mu below which no wall pays: c / (alpha S0) (1/mm)", 1.0 / k, ".4f")
    r.kv("slope dt*/dmu at the base = (1 - mu t*)/mu^2 (mm per 1/mm)", (1 - mu * base[0]) / mu ** 2, ".4f")
    r.line()
    rows = []
    for u in (0.6, 1.0, math.e / k, 1.5):
        t, b, p, d = optimum(alpha, s0, u, cy)
        regret = (cy * base[0] + alpha * s0 * math.exp(-u * base[0])) / (p + d) - 1.0
        rows.append([u, t, b, p + d, regret * 100.0])
    r.table(["mu (1/mm)", "t* (mm)", "B(t*)", "optimal cost", "base wall, extra cost (%)"], rows,
            [".4f", ".4f", ".4f", ".1f", ".2f"])
    r.save("companion/ch35/expected/l_f_sens.txt")


if __name__ == "__main__":
    main()
