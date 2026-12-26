"""WE 53-3: traceability map of an invented production lot (A-1046, tag c): the
recall scope forward, the narrowing backward, the clock error in decay
correction, and an integrity-only hash chain. No real process is described."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
# [start: solve]
edges = {
    "WL1": ["RUN1", "RUN2"], "WL2": ["RUN3"],
    "KIT1": ["B1", "B2", "B3"], "KIT2": ["B4"],
    "RUN1": ["B1"], "RUN2": ["B2", "B3"], "RUN3": ["B4"],
    "B1": ["V1", "V2"], "B2": ["V3", "V4", "V5"], "B3": ["V6"],
    "B4": ["V7", "V8"],
    "V1": ["S_a"], "V2": ["S_a"], "V3": ["S_b"], "V4": ["S_b"], "V5": ["S_c"],
    "V6": ["S_c"], "V7": ["S_d"], "V8": ["S_d"],
}
inv = m.invert(edges)
vials = sorted(x for x in edges if x.startswith("V"))
scope = {}
for s in ("WL1", "WL2", "KIT1", "KIT2", "RUN2"):
    f = m.trace_forward(edges, s)
    scope[s] = (sorted(x for x in f if x.startswith("V")),
                sorted(x for x in f if x.startswith("S_")))
bw5 = m.trace_forward(inv, "V5")
bw6 = m.trace_forward(inv, "V6")
bw1 = m.trace_forward(inv, "V1")
common56 = sorted(bw5 & bw6)
common156 = sorted(bw5 & bw6 & bw1)
# [end: solve]
for s, (v, st) in scope.items():
    r.line("%-5s reaches %d of %d vials (%.3f), sites %s" % (s, len(v), len(vials), len(v) / len(vials), ",".join(st)))
r.kv("backward V5", ",".join(sorted(bw5)))
r.kv("backward V6", ",".join(sorted(bw6)))
r.kv("common to V5 and V6", ",".join(common56))
r.kv("common to V1, V5, V6", ",".join(common156))
r.kv("nodes and edges", f"{len(set(edges) | {v for vs in edges.values() for v in vs})}, {sum(len(v) for v in edges.values())}", "")
tc = c.DS["clock_error_min"]
hl = c.data.half_life("F-18") / 60.0   # minutes, book data (ENSDF)
r.kv("clock error", tc, ".1f", "min")
r.kv("decay-correction error 1-exp(-ln2 dt/T)", m.decay_correction_error(hl * 60.0, tc * 60.0), ".5f")
r.kv("first order ln2 dt/T", math.log(2.0) * tc / hl, ".5f")
recs = ["R%d" % i for i in range(1, 9)]
h = m.chain_hash(recs)
h2 = m.chain_hash([x if i != 2 else "R3x" for i, x in enumerate(recs)])
r.kv("links that differ after altering record 3", sum(1 for a, b in zip(h, h2) if a != b), "d")
r.kv("clock error that makes 3 percent", 109.77 * __import__("math").log2(1 / 0.97), ".2f", "min")
r.save(c.out("we3"))
c.publish(we3_wl1_share=len(scope["WL1"][0]) / 8, we3_run2_share=len(scope["RUN2"][0]) / 8,
          we3_decay_err=m.decay_correction_error(hl * 60.0, tc * 60.0))
