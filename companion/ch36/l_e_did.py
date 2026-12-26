"""Lesson sec-ch36-e-did: defence in depth as a chain of barriers (escape
fractions multiply) and as levels (failure probabilities multiply), and what
a shared cause does to the product. Output: expected/l_e_did.txt"""
import common as c
from common import Report, m


# [start: solve]
def barrier_chain():
    f = c.a36("barrier_escape")
    names = list(f)
    full = m.retention_product([f[k] for k in names])
    without = {k: m.retention_product([f[j] for j in names if j != k])
               for k in names}
    return names, f, full, without
# [end: solve]


def main():
    names, f, full, without = barrier_chain()
    r = Report()
    r.table(["barrier", "escape fraction", "chain without it", "x worse"],
            [[k, f[k], without[k], without[k] / full] for k in names],
            ["s", ".2f", ".3e", ".1f"])
    r.line()
    r.kv("chain with all four barriers", full, ".3e")
    r.kv("1 / chain (overall retention)", 1.0 / full, ".0f")
    r.line()
    o = c.a36("organisational_factor")
    p = o["p_levels"]
    r.line("levels: probabilities that a level fails when called upon")
    r.kv("product of four levels (independent)", m.levels_failure(p), ".3e")
    rows = []
    for b in o["beta_org"]:
        P = m.levels_failure(p, b, o["p_org"])
        rows.append([b, P, P / m.levels_failure(p)])
    r.table(["beta_org", "P(all fail)", "x independent"], rows,
            [".2f", ".3e", ".2f"])
    r.save(c.out("l_e_did"))


if __name__ == "__main__":
    main()
