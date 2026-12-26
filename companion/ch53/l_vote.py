"""Lesson d-vote: koon voting, missed trips against spurious trips, with and
without a common cause. Channel numbers from register A-1040/A-1041."""
import math

import common as c
import model as m
from homayoun.report import Report

q = m.channel_unavailability(c.LAM_DU, c.LAM_DD, c.T_PROOF, c.MTTR)
ls, mt = c.LAM_S, c.MTTR
beta = c.BETA
archs = [("1oo1", 1, 1), ("1oo2", 2, 1), ("2oo2", 2, 2), ("2oo3", 3, 2),
         ("1oo3", 3, 1), ("2oo4", 4, 2), ("3oo4", 4, 3)]
r = Report()
r.kv("channel unavailability q (mean)", q, ".4e")
r.kv("beta (Chapter 5, tag c)", beta, ".2f")
r.kv("beta spurious (A-1042, tag c)", c.BETA_S, ".2f")
r.line()
r.line("missed-trip probability: independent, and with beta")
rows = []
for name, n, k in archs:
    qi = m.missed_trip(q, n, k)
    qb = m.missed_trip_beta(q, n, k, beta)
    rows.append([name, qi, qb, beta * q])
r.table(["koon", "independent", "with beta", "beta*q floor"], rows,
        ["", ".3e", ".3e", ".3e"], [6, 12, 12, 13])
r.line()
r.line("spurious-trip rate, 1/a, independent: exact, leading order; with beta_S")
rows = []
for name, n, k in archs:
    ex = m.spurious_rate(ls, mt, n, k) * c.HOURS_PER_YEAR
    ap = m.spurious_rate_approx(ls, mt, n, k) * c.HOURS_PER_YEAR
    wb = m.spurious_rate_beta(ls, mt, n, k, c.BETA_S) * c.HOURS_PER_YEAR
    rows.append([name, ex, ap, wb])
r.table(["koon", "exact", "leading", "with beta_S"], rows,
        ["", ".3e", ".3e", ".3e"], [6, 11, 11, 11])
r.line()
r.line("the trade: ratio to the 1oo1 channel")
q1 = m.missed_trip_beta(q, 1, 1, beta)
s1 = ls * c.HOURS_PER_YEAR
rows = []
for name, n, k in archs:
    mb = m.missed_trip_beta(q, n, k, beta)
    sp = m.spurious_rate_beta(ls, mt, n, k, c.BETA_S) * c.HOURS_PER_YEAR
    rows.append([name, mb / q1, sp / s1])
r.table(["koon", "missed / 1oo1", "spurious / 1oo1"], rows, ["", ".4g", ".4g"], [6, 14, 16])
r.line()
r.line("hand check 2oo3 independent: 3 q^2 (1-q) + q^3")
r.kv("3 q^2 (1-q) + q^3", 3 * q**2 * (1 - q) + q**3, ".5e")
r.kv("model.missed_trip(q,3,2)", m.missed_trip(q, 3, 2), ".5e")
r.kv("3 q^2 (leading)", 3 * q**2, ".5e")
r.line()
r.line("degraded mode, 2oo3 with one channel out for test (independent only)")
r.kv("counted as a command -> 1oo2 missed", m.missed_trip(q, 2, 1), ".4e")
r.kv("not counted -> 2oo2 missed", m.missed_trip(q, 2, 2), ".4e")
r.kv("1oo2 spurious 1/a", m.spurious_rate(ls, mt, 2, 1) * c.HOURS_PER_YEAR, ".4e")
r.kv("2oo2 spurious 1/a", m.spurious_rate(ls, mt, 2, 2) * c.HOURS_PER_YEAR, ".4e")
r.kv("full 2oo3 missed", m.missed_trip(q, 3, 2), ".4e")
r.line()
r.line("eight cases with an easy number, q = 0.1 per channel")
import itertools
for need in (1, 2, 3):
    tot = 0.0
    for st in itertools.product((0, 1), repeat=3):          # 1 = silent
        if 3 - sum(st) < need:
            tot += 0.1 ** sum(st) * 0.9 ** (3 - sum(st))
    r.kv("%d of 3 needed: no command" % need, tot, ".3f")
r.line()
r.line("Chapter 38 key sd.fail_per_demand (tag m), the WHOLE shutdown function")
k38 = c.ch38()["sd.fail_per_demand"]
r.kv("value (its own tag c inputs, beta 0.1)", k38["value"], ".4e")
r.line("not comparable with the rows above: different inputs, rods included")
r.save(c.out("l_vote"))
c.publish(q_ch=q,
          m_1oo1=m.missed_trip_beta(q, 1, 1, beta),
          m_1oo2_b=m.missed_trip_beta(q, 2, 1, beta),
          m_2oo3_b=m.missed_trip_beta(q, 3, 2, beta),
          m_2oo4_b=m.missed_trip_beta(q, 4, 2, beta),
          m_2oo3_i=m.missed_trip(q, 3, 2),
          s_2oo3=m.spurious_rate(ls, mt, 3, 2) * c.HOURS_PER_YEAR,
          s_1oo2=m.spurious_rate(ls, mt, 2, 1) * c.HOURS_PER_YEAR)
