"""Lesson e-redund: what redundancy buys and where it stops (beta floor),
and a dependency made by sharing the repair crew."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
q = 3.0e-3
r.line(f"n identical units in parallel, q = {q:g} per demand")
rows = []
for n in (1, 2, 3, 4):
    rows.append([n, m.parallel_fail(q, n), m.beta_parallel(q, n, c.BETA),
                 m.beta_parallel(q, n, 0.02), c.BETA * q])
r.table(["n", "independent", "beta=0.10", "beta=0.02", "floor beta q"], rows,
        [".0f", ".2e", ".2e", ".2e", ".2e"])
r.line()
r.line("two repairable units, lam = 1/40 d, mu = 1/1.2 d (Chapter 5 chain)")
lam, mu = 1 / 40.0, 1 / 1.2
rows = []
for crews in (2, 1):
    p = m.birth_death_state(lam, mu, 2, crews)
    rows.append([crews, p[0], p[1], p[2]])
u1 = lam / (lam + mu)
r.table(["crews", "P(0 down)", "P(1 down)", "P(2 down)"], rows, [".0f", ".6f", ".6f", ".3e"])
r.kv("product form u^2 (independent repair)", u1 ** 2, ".3e")
r.kv("ratio of 2-down, 1 crew over 2 crews",
     m.birth_death_state(lam, mu, 2, 1)[2] / m.birth_death_state(lam, mu, 2, 2)[2], ".4f")
pt = m.birth_death_state(lam, mu, 2, 1, t=20.0)
r.kv("1 crew, transient P(2 down) at 20 d", pt[2], ".3e")
r.save(c.out("l_redund"))
