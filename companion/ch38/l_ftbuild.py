"""Lesson f-build: reading a fault tree as a Boolean function. The truth
table of the small tree (top event for every state of the six basic events
that matter), and the gate-by-gate probability a naive reader would compute."""
from itertools import product

import common as c
import model as m
from homayoun.report import Report

r = Report()
r.line("small tree: TOP = ELEC or CCF or (train A fails and train B fails)")
r.line("train X fails = pump X or valve X")
r.line()
p = c.small_p()
r.table(["event", "meaning", "probability"],
        [["PA", "pump A independent failure", p["PA"]],
         ["PB", "pump B independent failure", p["PB"]],
         ["VA", "valve A fails", p["VA"]], ["VB", "valve B fails", p["VB"]],
         ["CCF", "common cause of both pumps", p["CCF"]],
         ["ELEC", "shared supply fails", p["ELEC"]]],
        ["s", "s", ".3e"])
r.line()
# truth table over the four train events with ELEC = CCF = 0
r.line("truth table (ELEC = CCF = 0): train A, train B, TOP")
rows = []
for pa, va, pb, vb in product((0, 1), repeat=4):
    ta, tb = pa or va, pb or vb
    rows.append([f"{pa}{va}", f"{pb}{vb}", int(ta), int(tb), int(ta and tb)])
r.table(["PA VA", "PB VB", "train A", "train B", "TOP"], rows,
        ["s", "s", ".0f", ".0f", ".0f"])
r.line()
# gate-by-gate probabilities
ta = 1 - (1 - p["PA"]) * (1 - p["VA"])
tb = 1 - (1 - p["PB"]) * (1 - p["VB"])
both = ta * tb
top = 1 - (1 - p["ELEC"]) * (1 - p["CCF"]) * (1 - both)
r.kv("P(train A fails)", ta, ".4e")
r.kv("P(train B fails)", tb, ".4e")
r.kv("P(both trains fail) = product", both, ".4e")
r.kv("P(TOP), gate by gate", top, ".4e")
mcs = m.mocus(c.SMALL_TREE, "TOP")
r.kv("P(TOP), exact", m.exact_mcs(mcs, p), ".4e")
r.save(c.out("l_ftbuild"))
