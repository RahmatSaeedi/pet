"""Lesson e-div: where the common-cause share comes from, how diversity
removes part of it (partition model, A-1042 tag c), and what a fourth identical
channel buys against a diverse second system."""
import common as c
import model as m
from homayoun.report import Report

q = m.channel_unavailability(c.LAM_DU, c.LAM_DD, c.T_PROOF, c.MTTR)
W, D = c.CCF["weights"], c.CCF["removed_by_diversity"]
beta0 = c.BETA
r = Report()
r.line("partition model: beta = beta0 x sum_i w_i (1 - d_i); w from A-1042")
r.table(["cause class", "w_i", "d_i", "kept w(1-d)"],
        [[k, W[k], D[k], W[k] * (1 - D[k])] for k in W],
        ["", ".2f", ".2f", ".3f"], [12, 6, 6, 12])
kept = sum(W[k] * (1 - D[k]) for k in W)
beta_div = beta0 * kept
r.kv("sum of weights", sum(W.values()), ".2f")
r.kv("kept fraction", kept, ".3f")
r.kv("beta0 (Chapter 5 key, tag c)", beta0, ".3f")
r.kv("beta with diversity", beta_div, ".4f")
r.line()
r.line("channel q = %.4e; options for the trip function" % q)
r.line("(A) 1oo2 identical          (B) 2oo3 identical")
r.line("(C) 2oo4 identical          (D) 2oo3, every pair diverse: beta_div")
r.line("(E) two diverse 1oo2 groups in parallel, each internally beta0,")
r.line("    the two groups sharing only beta_div")
a = m.missed_trip_beta(q, 2, 1, beta0)
b = m.missed_trip_beta(q, 3, 2, beta0)
cc = m.missed_trip_beta(q, 4, 2, beta0)
r.kv("A: 1oo2 with beta0", a, ".4e")
r.kv("B: 2oo3 with beta0", b, ".4e")
r.kv("C: 2oo4 with beta0", cc, ".4e")
# 2oo3 whose common part is reduced by diversity of one in three channels:
# only beta_div applies between the diverse channel and the others
e1 = m.missed_trip_beta(q, 3, 2, beta_div)
r.kv("D: 2oo3 with beta_div", e1, ".4e")
# a diverse second 1oo2 group: system fails if both groups fail
g1 = m.missed_trip_beta(q, 2, 1, beta0)
e2 = g1 * g1 + beta_div * g1
r.kv("E: two diverse 1oo2: g^2 + beta_div g", e2, ".4e")
r.kv("A / B", a / b, ".4f")
r.kv("B / C", b / cc, ".4f")
r.kv("B / D (diversity inside the vote)", b / e1, ".3f")
r.kv("B / E", b / e2, ".3f")
r.kv("C / E (same four channels)", cc / e2, ".3f")
r.line()
r.line("floor reading: beta q for each beta")
r.kv("beta0 q", beta0 * q, ".4e")
r.kv("beta_div q", beta_div * q, ".4e")
r.save(c.out("l_ccf"))
c.publish(beta_div=beta_div, kept=kept, ccf_A=a, ccf_B=b, ccf_C=cc, ccf_D=e1, ccf_E=e2)
