"""Lesson f-quant: rare-event, min-cut upper bound and exact quantification
(three implementations: inclusion-exclusion, Shannon on the cut sets, gate
enumeration), and how the approximation degrades when probabilities grow.
Also the gate-by-gate error caused by a repeated event."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
mcs = m.mocus(c.SMALL_TREE, "TOP")
p0 = c.small_p()
r.line("small tree, every basic-event probability multiplied by a scale s")
rows = []
for s in (1.0, 10.0, 30.0, 100.0, 200.0):
    p = {k: min(v * s, 1.0) for k, v in p0.items()}
    ex = m.exact_mcs(mcs, p)
    re, ub = m.rare_event(mcs, p), m.mcub(mcs, p)
    rows.append([s, ex, re, re / ex - 1, ub / ex - 1])
r.table(["scale", "exact", "rare-event", "RE rel.err", "MCUB rel.err"], rows,
        [".0f", ".4e", ".4e", ".2e", ".2e"])
r.line()
p = p0
ie, terms = m.inclusion_exclusion(mcs, p)
r.line("inclusion-exclusion terms S_r (sum over r-fold cut-set unions)")
for i, t in enumerate(terms, 1):
    r.kv(f"S_{i}", t, ".4e")
r.kv("alternating sum", ie, ".10e")
r.kv("Shannon on the cut sets", m.exact_mcs(mcs, p), ".10e")
r.kv("gate-level enumeration", m.exact_enum(c.SMALL_TREE, "TOP", p), ".10e")
r.kv("rare-event sum = S_1", m.rare_event(mcs, p), ".10e")
c.publish(quant_rare=m.rare_event(mcs, p), quant_ie=ie, quant_shannon=m.exact_mcs(mcs, p),
          quant_enum=m.exact_enum(c.SMALL_TREE, "TOP", p))
r.line()
# repeated event: two trains share a single supply event S
tree = {"TOP": ("AND", ["A", "B"]), "A": ("OR", ["X", "S"]), "B": ("OR", ["Y", "S"])}
q = {"X": 3e-3, "Y": 3e-3, "S": 1e-3}
ta = 1 - (1 - q["X"]) * (1 - q["S"])
naive = ta * ta
mc2 = m.mocus(tree, "TOP")
r.line("repeated event: A = X or S, B = Y or S, TOP = A and B")
r.kv("naive product P(A)P(B)", naive, ".4e")
r.kv("exact (cut sets {S}, {X,Y})", m.exact_mcs(mc2, q), ".4e")
r.kv("naive / exact", naive / m.exact_mcs(mc2, q), ".4f")
r.save(c.out("l_quant"))
