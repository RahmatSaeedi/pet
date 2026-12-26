"""Lesson c2: the air-kerma constant built by hand, line by line, for four
nuclides (F-18, Co-60, Na-24, Lu-177), and the cuts the line list carries."""
import math
import common as c
import model as m

E, mu = c.air()
r = c.Report()
for n in ("F-18", "Co-60", "Na-24", "Lu-177"):
    ln = sorted(c.lines(n), key=lambda x: -x[1] * x[0])
    # [start: lines]
    s = 0.0
    rows = []
    for E_keV, y in ln[:6]:
        mu_i = m.mu_en_air(E_keV / 1e3, E, mu)        # cm2/g, log-log
        term = y * (E_keV / 1e3) * mu_i               # MeV cm2/g per decay
        s += term
        rows.append([E_keV, y, mu_i, term])
    # [end: lines]
    allsum = sum(y * (e / 1e3) * m.mu_en_air(e / 1e3, E, mu) for e, y in c.lines(n))
    r.line(f"{n}: the six largest contributions of {len(ln)} lines")
    r.table(["E keV", "y", "mu_en/rho", "y E mu"], rows, [".1f", ".4f", ".5f", ".5f"])
    r.kv("  sum of the six", s, ".5f", "MeV cm2/g")
    r.kv("  sum of all lines", allsum, ".5f", "MeV cm2/g")
    r.kv("  six lines carry", s / allsum, ".4f")
    r.kv("  Gamma_K, all lines", c.gamma_K(n), ".4f", "uGy m2/(MBq h)")
    r.line()
# the three factors for the table of the lesson
r.line("mu_en/rho of air by energy (NIST, log-log interpolation)")
r.table(["E keV", "mu_en/rho"], [[e, m.mu_en_air(e / 1e3, E, mu)] for e in (30, 60, 100, 300, 511, 1000, 2000, 6129)],
        [".0f", ".5f"])
r.line()
# what the cuts remove: lines below 30 keV and below y = 1e-4 are not in the list
r.kv("conversion factor, MeV cm2/g to uGy m2/(MBq h)", m.MEV_J * 1e3 / (4 * math.pi * 1e4) * 1e6 * 3600 * 1e6, ".4e")
r.save(c.out("l_c2_lines"))
