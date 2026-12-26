r"""Lesson i-expand: from two scanners to three at the same rooms-per-scanner ratio.  What pooling does to
blocking (Erlang B, exact) and to the clinical day (DES); what the third scanner does to availability."""
import math

import numpy as np

import common as c
import model as m

N_DAYS = int(c.DES["n_days"])
SEED = int(c.DES["seed"])
REL = c.REL
SLOT = c.ACQ + c.OVERHEAD
HOLD = c.RT["prep_min"] + c.RT["inject_min"] + c.UPTAKE + c.RT["clean_min"]

r = c.Report()
# [start: pooling]
rows = []
for ns, R in ((2, 6), (3, 9), (4, 12)):
    a = ns / SLOT * HOLD
    b0 = m.erlang_b(2 / SLOT * HOLD, 6)
    rows.append((ns, R, R / ns, a, m.erlang_b(a, R),
                 m.erlang_b(a, R) / b0))
# [end: pooling]
r.table(["scanners", "rooms", "per scanner", "load a", "Erlang B", "vs 2 scan"],
        [list(x) for x in rows], ["d", "d", ".1f", ".3f", ".5f", ".3f"])
r.line()
r.line("the clinical day with three scanners, same random-number scheme")
P3 = c.base_params(n_scanners=int(c.PET_SCANNERS_X))
rows = []
for R in c.EXP["rooms_to_sweep"]:
    res = m.run_days(P3, R, N_DAYS, SEED)
    w, ws = m.mean_se(res["waited"])
    o, os_ = m.mean_se(res["oow"])
    pk, _ = m.mean_se(res["peak"])
    lt, lts = m.mean_se(res["late_min"])
    rows.append((R, w, ws, pk, o * 100, os_ * 100, lt))
r.table(["rooms", "waits/day", "se", "peak", "out-win %", "se %", "late min"],
        [list(x) for x in rows], ["d", ".4f", ".4f", ".2f", ".2f", ".2f", ".2f"])
r.line()
r.kv("days per row", N_DAYS, "d")
r.kv("patients per day, 3 scanners (mean)", float(np.mean(m.run_days(P3, 9, 500, SEED)["scanned"])), ".3f")
a3 = m.avail_renewal(REL["failures_per_year"], REL["mttr_days"], REL["pm_per_year"], REL["pm_days"])
p2 = m.k_of_n(a3, 2)
p3 = m.k_of_n(a3, 3)
r.kv("two scanners: at least one up", p2[1] + p2[2], ".6f")
r.kv("three scanners: at least two up", p3[2] + p3[3], ".6f")
r.kv("three scanners: all three up", p3[3], ".6f")
r.kv("two scanners: both up", p2[2], ".6f")
npd = c.base_params()["n_per_scanner"]
absorb = REL["overtime_h"] * 60.0 / SLOT
lost2 = (p2[1] * max(0.0, npd - absorb) + p2[0] * 2 * npd) * c.C34["days_per_year"]
# p3[2] = exactly one scanner down: npd patients are displaced and the two scanners still up absorb
# 2*absorb of them in overtime; p3[1] = two down: 2*npd displaced, one scanner absorbs `absorb`.
lost3 = (p3[2] * max(0.0, npd - 2 * absorb) + p3[1] * max(0.0, 2 * npd - absorb) + p3[0] * 3 * npd) * c.C34["days_per_year"]
r.kv("lost patients per year, 2 scanners", lost2, ".1f")
r.kv("lost patients per year, 3 scanners", lost3, ".1f")
r.kv("share of demand lost, 2 scanners", lost2 / (2 * npd * c.C34["days_per_year"]), ".5f")
r.kv("share of demand lost, 3 scanners", lost3 / (3 * npd * c.C34["days_per_year"]), ".5f")
c.save(r, "l_expand")
