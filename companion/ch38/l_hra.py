"""Lesson h-hra: human error probability from a lognormal response time and
the time available; sensitivity to median and spread; dependence between two
actions by a simple conditional model."""
import common as c
import model as m
from homayoun.report import Report, write_csv

med, sig, ex = c.HRA["hra_median_min"], c.HRA["hra_sigma"], c.HRA["hra_exec"]
r = Report()
r.line(f"response time lognormal: median {med} min, sigma {sig}")
r.line(f"execution error probability {ex}")
r.kv("error factor EF = exp(1.645 sigma)", __import__("math").exp(m.Z95 * sig), ".2f")
r.line()
rows = []
for T in (20.0, 30.0, 45.0, 60.0, 90.0, 120.0, 240.0, 720.0):
    h, late = m.hep_time(T, med, sig, ex)
    rows.append([T, T / med, late, h])
r.table(["T avail min", "T/median", "P(late)", "HEP"], rows,
        [".0f", ".2f", ".3e", ".3e"])
r.line()
r.line("sensitivity at T = 90 min")
rows = []
for md, sg in ((10, 0.7), (20, 0.7), (40, 0.7), (20, 0.35), (20, 1.0), (20, 1.4)):
    h, late = m.hep_time(90.0, md, sg, ex)
    rows.append([md, sg, late, h])
r.table(["median min", "sigma", "P(late)", "HEP"], rows, [".0f", ".2f", ".3e", ".3e"])
r.line()
r.line("dependence of a second action: P(B|A failed) = d + (1-d) P(B)")
pb = 1.0e-2
rows = [[d, d + (1 - d) * pb, pb * (d + (1 - d) * pb)] for d in (0.0, 0.05, 0.15, 0.5, 1.0)]
r.table(["d", "P(B|A fail)", "P(A and B) with P(A)=1e-2"], rows, [".2f", ".3e", ".3e"])
r.save(c.out("l_hra"))
write_csv("diagrams/data/ch38-hep.csv", ["T", "hep"],
          [[x, m.hep_time(x, med, sig, ex)[0]] for x in range(10, 361, 5)])
