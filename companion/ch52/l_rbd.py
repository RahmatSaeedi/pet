"""Lesson g-rbd: unavailability of the supply to classes 2 and 3, by reduction and by enumeration."""
import itertools

import common as c
import model as m
from homayoun.report import Report

r = Report()
ie, rec, ps, rel = c.IE, c.REC, c.PSA, c.REL
# [start: solve]
q_grid = ie["loop_per_a"] * rec["offsite_tau_h"] / 8760.0     # per feeder
q_feed_pair = m.beta_parallel_2(q_grid, c.BETA5)
q_tr_pair = m.beta_parallel_2(rel["tr_q"], c.BETA5)
q_bus = ps["bus_per_h"] * c.TESTING["mttr_h"]
q_utility = 1 - (1 - q_feed_pair) * (1 - q_tr_pair)
q_dg_one = ps["edg_fts"] + ps["edg_ftr_per_h"] * c.TESTING["mission_h"]
q_dg_pair = m.beta_parallel_2(q_dg_one, c.BETA5)
q_dg_path = 1 - (1 - q_dg_pair) * (1 - rel["ats_fts"])
q_sources = q_utility * q_dg_path
q_system = 1 - (1 - q_sources) * (1 - q_bus)
# [end: solve]
r.kv("grid outage unavailability, one feeder", q_grid, ".3e")
r.kv("two feeders, beta 0.10", q_feed_pair, ".3e")
r.kv("two transformers, beta 0.10", q_tr_pair, ".3e")
r.kv("utility path (feeders, transformers)", q_utility, ".3e")
r.kv("one diesel (start + 24 h run)", q_dg_one, ".3e")
r.kv("two diesels, beta 0.10", q_dg_pair, ".3e")
r.kv("diesel path with the transfer switch", q_dg_path, ".3e")
r.kv("sources in parallel", q_sources, ".3e")
r.kv("LV bus (one, in series)", q_bus, ".3e")
r.kv("supply unavailability with the bus", q_system, ".3e")
r.kv("share of it due to the bus", q_bus / q_system * 100, ".1f", "%")
r.line()
n_feed = 1 - (1 - q_grid ** 2) * (1 - rel["tr_q"] ** 2)
n_dg = 1 - (1 - q_dg_one ** 2) * (1 - rel["ats_fts"])
r.kv("sources, common cause removed (beta = 0)", n_feed * n_dg, ".3e")
r.kv("ratio with / without common cause", q_sources / (n_feed * n_dg), ".1f")
r.line()
blocks = {"feed": q_feed_pair, "tr": q_tr_pair, "bus": q_bus,
          "dg": q_dg_pair, "ats": rel["ats_fts"]}
names = list(blocks)
tot = 0.0
for st in itertools.product([0, 1], repeat=len(names)):     # 1 = failed
    p = 1.0
    for n_, s_ in zip(names, st):
        p *= blocks[n_] if s_ else 1 - blocks[n_]
    f = dict(zip(names, st))
    util_ok = not (f["feed"] or f["tr"])
    dg_ok = not (f["dg"] or f["ats"])
    if f["bus"] or not (util_ok or dg_ok):
        tot += p
r.kv("enumeration of the 32 states", tot, ".3e")
r.kv("ratio reduction / enumeration", q_system / tot, ".6f")
r.line()
r.line("what-if figures of the lesson, recomputed here (not part of the base case)")
q_bus4 = ps["bus_per_h"] * 4.0
q_sys4 = 1 - (1 - q_sources) * (1 - q_bus4)
q_bus2 = m.beta_parallel_2(q_bus, c.BETA5)
q_sys2 = 1 - (1 - q_sources) * (1 - q_bus2)
r.kv("bus repair time 4 h instead of 8 h", q_sys4, ".3e")
r.kv("reduction", (1 - q_sys4 / q_system) * 100, ".1f", "%")
r.kv("paired bus, beta 0.10: bus block", q_bus2, ".3e")
r.kv("paired bus: supply unavailability", q_sys2, ".3e")
r.kv("improvement factor", q_system / q_sys2, ".2f")
r.kv("share of the bus in that case", q_bus2 / q_sys2 * 100, ".1f", "%")
r.kv("sources in parallel (upstream duplications)", q_sources, ".3e")
q_util_c = 1 - (1 - q_grid) * (1 - q_tr_pair)
q_src_c = q_util_c * q_dg_path
r.kv("one common grid for both feeders: sources", q_src_c, ".2e")
r.kv("  ratio to the base case; share of the bus", f"{q_src_c / q_sources:.1f}; {100 * q_bus / (q_bus + q_src_c):.0f} %")
r.save(c.out("l_rbd"))
