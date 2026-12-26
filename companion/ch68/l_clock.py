r"""Lesson c-clock: what waiting does to each activation product.  Half-lives from the book data (a) only."""
import math

import common as c
import inventory as inv
import model as m

NUC = ["Mn-54", "Fe-55", "Co-60", "H-3", "Ni-63", "Ni-59", "C-14"]
GRID = c.A("deferral_grid")

r = c.Report()
r.line("Lesson c-clock: the decay clock of each product (half-lives, ENSDF)")
r.kv("full-power days per year (Ch 14)", c.FPD_PER_YEAR, ".1f", "d")
r.line()
rows = [[n, c.half_a(n)] + [m.remaining(c.lam_a(n), t) for t in GRID[1:]] for n in NUC]
r.table(["nuclide", "T1/2 a"] + [f"{t:g} a" for t in GRID[1:]], rows, ["s", ".4g"] + [".2e"] * (len(GRID) - 1))
r.line()
rows = []
for n in NUC:
    h = c.half_a(n)
    rows.append([n, h, h * math.log2(10.0), h * math.log2(1000.0), h * math.log2(1e6)])
r.table(["nuclide", "T1/2 a", "x1/10 a", "x1/1000 a", "x1e-6 a"], rows, ["s", ".4g", ".4g", ".4g", ".4g"])
r.line()
r.kv("Co-60 half-lives in 5 a", 5.0 / c.half_a("Co-60"), ".3f")
r.kv("Co-60 half-lives in 50 a", 50.0 / c.half_a("Co-60"), ".2f")
r.kv("Ni-63 left after 100 a", m.remaining(c.lam_a("Ni-63"), 100.0), ".4f")
r.kv("Ni-59 left after 100 a", m.remaining(c.lam_a("Ni-59"), 100.0), ".6f")
r.kv("C-14 left after 100 a", m.remaining(c.lam_a("C-14"), 100.0), ".6f")
r.line()
x0 = inv.component("grid")
r.line("grid plate: when two products have equal activity")
for a, b in (("Co-60", "Ni-63"), ("Co-60", "Fe-55")):
    ratio = x0[a] / x0[b]
    t_eq = math.log(ratio) / (c.lam_a(a) - c.lam_a(b)) if ratio > 1 else math.log(1.0 / ratio) / (c.lam_a(b) - c.lam_a(a))
    r.kv(f"  {a}/{b} at shutdown", ratio, ".4f")
    r.kv(f"  equal activity after", t_eq, ".2f", "a")
r.kv("Co-60 / Ni-63 at 30 a", inv.component("grid", 30.0)["Co-60"] / inv.component("grid", 30.0)["Ni-63"], ".4f")
r.kv("Co-60 / Ni-63 at 100 a", inv.component("grid", 100.0)["Co-60"] / inv.component("grid", 100.0)["Ni-63"], ".3e")
c.save(r, "l_clock")
