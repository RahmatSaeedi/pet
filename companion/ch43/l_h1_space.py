"""Lesson sec-ch43-h-space: net-to-gross factor as 1/(1+allowances); one worked
decomposition and the campus programme (A-850). Output: expected/l_h1_space.txt"""
import common as c
from common import Report, m


def main():
    s = c.m.reg("space_programme")
    r = Report()
    sp = s["allowance_split_F"]
    # [start: solve]
    allow = sum(sp.values())
    eta_F = 1.0 / (1.0 + allow)
    rows, ratio = c.m.space()
    gross_total = sum(x[3] for x in rows)
    net_total = sum(x[1] for x in rows)
    foot = sum(x[5] for x in rows)
    # [end: solve]
    r.kv("allowances (circ + services + structure)", allow, ".3f")
    r.kv("eta = 1/(1+allowances)", eta_F, ".4f")
    r.kv("registered eta for F", s["net_to_gross"]["F"], ".4f")
    r.line()
    r.table(["unit", "net m2", "eta", "gross m2", "floors", "footprint m2"],
            [[x[0], x[1], x[2], x[3], x[4], x[5]] for x in rows],
            ["", ".0f", ".2f", ".0f", "d", ".0f"])
    r.line()
    r.kv("net total", net_total, ".0f", "m2")
    r.kv("gross total", gross_total, ".0f", "m2")
    r.kv("campus net-to-gross", net_total / gross_total, ".4f")
    r.kv("footprint total", foot, ".0f", "m2")
    r.kv("site area (x3.5)", foot * ratio, ".0f", "m2")
    r.kv("site area", foot * ratio / 1e4, ".2f", "ha")
    r.kv("gross share of the three largest", sum(sorted((x[3] for x in rows), reverse=True)[:3]) / gross_total, ".3f")
    r.save(c.OUT + "l_h1_space.txt")


if __name__ == "__main__":
    main()
