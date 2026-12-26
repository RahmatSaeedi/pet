"""Lesson e-ccf: the beta-factor model built from independent and common
events; reproduces Chapter 5's two-supplier table; three trains in the
multiple-Greek-letter form."""
import common as c
import model as m
from homayoun import data
from homayoun.report import Report

r = Report()
a = data.reg("reliability.daily_availability")["regional_supplier"]
u = 1 - a
tree = {"TOP": ("OR", ["CCF", "BOTH"]), "BOTH": ("AND", ["A", "B"])}
r.line(f"two suppliers, u = {u:.2f} per day (Chapter 5 A-083); days lost per 250 d")
rows = []
for beta in (0.0, 0.02, 0.05, 0.10, 0.20, 0.50, 1.0):
    p = {"A": (1 - beta) * u, "B": (1 - beta) * u, "CCF": beta * u}
    mcs = m.mocus(tree, "TOP")
    ex = m.exact_mcs(mcs, p)
    ch5 = 1 - c.m5.identical_with_ccf(a, 2, beta)
    rows.append([beta, ex * 250, ch5 * 250, m.rare_event(mcs, p) * 250])
r.table(["beta", "tree exact", "Chapter 5 formula", "rare-event"], rows,
        [".2f", ".4f", ".4f", ".4f"])
r.line()
qt = 3.0e-3
r.line(f"three trains, Qt = {qt:g}; beta = {c.BETA}, gamma = {c.GAMMA_MGL}")
q1, q2, q3 = m.mgl3(qt, c.BETA, c.GAMMA_MGL)
r.kv("Q1 (one train alone)", q1, ".3e")
r.kv("Q2 (one given pair)", q2, ".3e")
r.kv("Q3 (all three)", q3, ".3e")
r.kv("2-of-3 system, independent only", 3 * qt ** 2, ".3e")
r.kv("2-of-3 system, with MGL", m.two_of_three_fail_mgl(qt, c.BETA, c.GAMMA_MGL), ".3e")
r.kv("1-of-3 system, with MGL (rare event)", q1 ** 3 + 3 * q1 * q2 + q3, ".3e")
r.kv("1-of-3 system, independent only", qt ** 3, ".3e")
r.line()
# four rods, two failures are enough: the beta model counts only "all four"
qr, g, dl = c.C["rod_fti"], 0.5, 0.5
common = c.BETA * qr * (6 * (1 - g) / 3 + 4 * g * (1 - dl) / 3 + g * dl)
qsd = m.exact_mcs(m.mocus(c.SD_TREE, "SD_FAIL"), c.sd_p())
r.line(f"rods, 2 failures of 4 are enough, gamma = delta = {g}")
r.kv("common term, beta model", c.BETA * qr, ".3e")
r.kv("common term, multiple Greek letters", common, ".3e")
r.kv("q1 would become", qsd + common - c.BETA * qr, ".3e")
r.kv("  relative change", (common - c.BETA * qr) / qsd, ".3f")
r.save(c.out("l_ccf"))
