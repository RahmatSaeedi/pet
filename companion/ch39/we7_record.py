"""WE 39-7 (G): teaching decision record: which release path and which
pathway the campus teaching analysis carries forward."""
import chain as ch
import common as c
from common import Report

net = ch.network()
r = Report()
rows = []
for cat in ("RC1", "RC2"):
    for path in ("vented", "isolated"):
        Q = ch.released_activity(cat, path)
        for x in (300.0, 1000.0):
            d = ch.dose_per_nuclide(Q, "D", x, path)
            rows.append([f"{cat} {path[:4]}", x, d["cg_fin"].sum(), d["thy"].sum()])
r.table(["case", "x m", "cloud Gy", "thyroid Gy"], rows, ["s", ".0f", ".2e", ".2e"])
big = max(rows, key=lambda z: z[3])
r.line()
r.line("largest thyroid dose of the eight cases: %s at %.0f m, %.2e Gy" % (big[0], big[1], big[3]))
r.line("largest cloud dose of the eight cases:   %s" % max(rows, key=lambda z: z[2])[0])
c.save(r, "we7_record")
