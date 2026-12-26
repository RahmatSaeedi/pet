"""Lesson e-blocks: series, parallel and k-out-of-n from the structure
function; time-dependent reliability of the same blocks. Chapter 5's supplier
numbers (A-083, 0.95) are read by name."""
import math
import common as c
import model as m
from homayoun import data
from homayoun.report import Report
from itertools import product

r = Report()
q = 0.05
r.line("three units, each failing with q = 0.05; success needs k of 3")
rows = []
for k in (1, 2, 3):
    brute = sum(q ** sum(s) * (1 - q) ** (3 - sum(s))
                for s in product((0, 1), repeat=3) if (3 - sum(s)) < k)
    rows.append([k, m.kofn_fail(q, 3, k), brute, c.m5.k_of_n(1 - q, 3, k)])
r.table(["k", "fail (formula)", "fail (enumerated)", "Ch5 k_of_n success"],
        [[a, b, cc, 1 - d] for a, b, cc, d in rows], [".0f", ".6f", ".6f", ".6f"])
r.line()
lam = 2.0e-5
r.line("reliability over a mission of t hours, units with lam = 2e-5 /h")
rows = []
for t in (1000.0, 10000.0, 50000.0):
    R = math.exp(-lam * t)
    rows.append([t, R, R ** 3, 1 - (1 - R) ** 3,
                 sum(math.comb(3, j) * R ** j * (1 - R) ** (3 - j) for j in (2, 3))])
r.table(["t h", "R unit", "series 3", "parallel 3", "2-of-3"], rows,
        [".0f", ".4f", ".4f", ".5f", ".5f"])
r.line()
a = data.reg("reliability.daily_availability")["regional_supplier"]
r.kv("Chapter 5 supplier availability (read by name)", a, ".2f")
r.kv("two in parallel, days lost per 250 d", (1 - c.m5.parallel_availability([a, a])) * 250, ".2f")
r.line()
r.line("two trains, each a sensor and a logic unit, every unit q = 0.05")
r.kv("separate trains, (1-(1-q)^2)^2", (1 - (1 - q) ** 2) ** 2, ".4f")
r.kv("every sensor feeds both logics, 1-(1-q^2)^2", 1 - (1 - q * q) ** 2, ".4f")
r.save(c.out("l_blocks"))
