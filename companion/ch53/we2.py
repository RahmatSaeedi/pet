"""WE 53-2: 1oo2 against 2oo3 on the same channel, missed-trip probability with
and without a common-cause fraction, and the spurious-trip rate (A-1040..1042)."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
q = m.channel_unavailability(c.LAM_DU, c.LAM_DD, c.T_PROOF, c.MTTR)
# [start: solve]
rows = []
for name, n, k in (("1oo2", 2, 1), ("2oo3", 3, 2)):
    qi = m.missed_trip(q, n, k)
    qb = m.missed_trip_beta(q, n, k, c.BETA)
    nu = m.spurious_rate(c.LAM_S, c.MTTR, n, k) * c.HOURS_PER_YEAR
    rows.append((name, qi, qb, nu))
# [end: solve]
r.kv("channel q", q, ".4e")
r.table(["koon", "independent", "with beta", "spurious 1/a"],
        [[a, b, cc, d] for a, b, cc, d in rows], ["", ".3e", ".3e", ".3e"], [6, 12, 12, 13])
(_, i12, b12, s12), (_, i23, b23, s23) = rows
r.kv("independent: 2oo3 / 1oo2", i23 / i12, ".3f")
r.kv("with beta: 2oo3 / 1oo2", b23 / b12, ".4f")
r.kv("beta q floor", c.BETA * q, ".4e")
r.kv("spurious: 1oo2 / 2oo3", s12 / s23, ".1f")
r.kv("hand 1oo2 independent q^2", q * q, ".4e")
r.kv("hand 2oo3 independent 3q^2(1-q)+q^3", 3 * q * q * (1 - q) + q ** 3, ".4e")
r.kv("hand 1oo2 spurious, leading 2 lam_s", 2 * c.LAM_S * c.HOURS_PER_YEAR, ".4f")
sb = [m.spurious_rate_beta(c.LAM_S, c.MTTR, n, k, c.BETA_S) * c.HOURS_PER_YEAR for n, k in ((2, 1), (3, 2))]
r.kv("spurious with common part, 1oo2 and 2oo3", "%.4f, %.4f" % tuple(sb))
r.kv("unanswered demands per year at 0.3/a", "%.3e, %.3e" % (0.3 * b12, 0.3 * b23))
r.kv("break-even cost ratio", (sb[0] - sb[1]) / (0.3 * (b23 - b12)), ".0f")
r.kv("2oo3 with beta 0.05", m.missed_trip_beta(q, 3, 2, 0.05), ".3e")
r.kv("2oo4 with beta 0.10", m.missed_trip_beta(q, 4, 2, 0.10), ".3e")
r.save(c.out("we2"))
c.publish(we2_i12=i12, we2_i23=i23, we2_b12=b12, we2_b23=b23, we2_s12=s12, we2_s23=s23)
