"""Lesson g-routes: Ga-68 from generators (Chapter 4 model and prices) or
from the on-site cyclotron (68Zn(p,n), variable cost per dose A-086).

Generator route: Chapter 4's schedule model (we4_life.scenario) for the
3.70 GBq generator used 5 Ga-days a week over its shelf life, with the
Chapter 4 teaching prices (econ04, A-064): cost per dose served
(price + batches x cost per batch) / doses served (eq-ch05-ga68), and the
break-even number of doses per generator life against the cyclotron route
with the same batches-per-dose ratio. Chapter 4's EUR and this chapter's
currency unit are the same illustrative unit.
"""
from __future__ import annotations

from common import data, load
from homayoun.report import Report


# [start: solve]
def solve():
    life = load(4, "we4_life")
    a_big = data.reg("gen_ge68.a_cal_large_GBq")
    price = data.reg("econ04.price_generator_large_EUR")
    s = life.scenario(a_big, price, 5)                  # Ch 4 model
    c_b = data.reg("econ04.cost_per_batch_EUR")
    n, nb = s["served"], s["batches"]
    c_gen = (price + nb * c_b) / n                     # per dose served
    c_cyc = data.reg("costs.ga68_cyclotron_variable")  # per dose (A-086)
    r_b = nb / n                                       # batches per dose
    n_star = price / (c_cyc - c_b * r_b)               # doses per life
    weeks = life.shelf_weeks()
    return a_big, price, c_b, weeks, n, nb, c_gen, c_cyc, r_b, n_star
# [end: solve]


def main():
    a, price, c_b, weeks, n, nb, c_gen, c_cyc, r_b, n_star = solve()
    need = load(4, "we4_life").scenario(a, price, 5)["need"]
    r = Report()
    r.line(f"Ga-68: {a:g} GBq generator, 5 Ga-days/week, life {weeks} weeks")
    r.kv("generator price; cost per batch", f"{price:.0f}; {c_b:.0f}")
    r.kv("doses needed / served in its life", f"{need:.0f} / {n:.0f}")
    r.kv("labelling batches", nb, ".0f")
    r.kv("generator route, per dose served", c_gen, ".0f")
    r.kv("cyclotron route, per dose (A-086)", c_cyc, ".0f")
    r.kv("batches per dose", r_b, ".3f")
    r.kv("break-even doses per generator life", n_star, ".0f")
    r.kv("same, per week", n_star / weeks, ".1f")
    r.save("companion/ch05/expected/ga68_routes.txt")


if __name__ == "__main__":
    main()
