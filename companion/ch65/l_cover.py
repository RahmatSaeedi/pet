r"""Lessons d-evid and d-valid: coverage of requirements by evidence items, shared causes, and the age of
evidence against change (A-1282, A-1283).  Raw strings only."""
import itertools
import math

import common as c
import model as m
from common import Rep as Report

EV, VA = c.EV, c.VA
MAIN = __name__ == "__main__"


# [start: exact]
def p_all_verified_exact(covers, e):
    """P(every requirement has a valid item): enumerate the 2^k item states."""
    items = sorted(e)
    tot = 0.0
    for state in itertools.product([0, 1], repeat=len(items)):
        valid = {t for t, s in zip(items, state) if s}
        p = math.prod((1 - e[t]) if t in valid else e[t] for t in items)
        if all(any(t in valid for t in ts) for ts in covers.values()):
            tot += p
    return tot
# [end: exact]


def evidence():
    r = Report()
    e, cov, q = EV["items"], EV["covers"], EV["q_shared"]
    r.line("ten requirements, six evidence items (A-1282)")
    rows = []
    for k, ts in cov.items():
        pv = m.p_verified(ts, e)
        rows.append([k, " ".join(ts), len(ts), 1 - pv, 1 - (1 - q) * pv])
    r.table(["req", "items", "n", "P(not ver.)", "with shared"], rows,
            ["", "", "d", ".6f", ".6f"])
    r.line()
    single = [k for k, ts in cov.items() if len(ts) == 1]
    r.kv("requirements resting on one item", len(single))
    r.kv("expected unverified (independent)",
         sum(1 - m.p_verified(ts, e) for ts in cov.values()), ".5f")
    r.kv("expected unverified with shared cause q",
         sum(1 - m.p_verified_shared(ts, e, q) for ts in cov.values()), ".5f")
    naive = math.prod(m.p_verified(ts, e) for ts in cov.values())
    exact = p_all_verified_exact(cov, e)
    r.kv("P(all verified), product of marginals", naive, ".5f")
    r.kv("P(all verified), exact over item states", exact, ".5f")
    r.kv("P(all verified) exact, with shared cause", (1 - q) * exact, ".5f")
    r.kv("naive minus exact", naive - exact, ".5f")
    r.line()
    r.line("importance: expected unverified requirements if one item is certainly invalid")
    base = sum(1 - m.p_verified(ts, e) for ts in cov.values())
    rows = []
    for t in sorted(e):
        e2 = dict(e)
        e2[t] = 1.0
        ex = sum(1 - m.p_verified(ts, e2) for ts in cov.values())
        rows.append([t, e[t], ex, ex - base,
                     sum(1 for ts in cov.values() if ts == [t]),
                     sum(1 for ts in cov.values() if t in ts)])
    r.table(["item", "e", "E[unver]", "increase", "sole of", "used by"], rows,
            ["", ".2f", ".5f", ".5f", "d", "d"])
    if MAIN:
        r.save(c.out("l_evid"))
    return exact


def validity():
    r = Report()
    rate, dur = VA["change_rate_per_week"], VA["duration_days"]
    sysl = list(rate)
    r.line("age of evidence at the readiness date (A-1283)")
    r.line("single test lane; the last test ends at the readiness date")
    given = sysl
    smith = m.smith_order(sysl, rate, dur)
    rev = list(reversed(smith))
    bo, bv = m.best_order_bruteforce(sysl, rate, dur)
    r.line()
    rows = []
    for name, o in (("as listed", given), ("rate/duration ascending", smith),
                    ("reverse of that", rev), ("brute force best", list(bo))):
        rows.append([name, " ".join(o), m.expected_invalid(o, rate, dur)])
    r.table(["order", "systems first to last", "E[invalid]"], rows,
            ["", "", ".5f"])
    r.line()
    r.kv("orders searched", math.factorial(len(sysl)))
    r.kv("smith order equals brute force", tuple(smith) == tuple(bo))
    r.kv("expected invalid, worst order",
         max(m.expected_invalid(o, rate, dur)
             for o in itertools.permutations(sysl)), ".5f")
    r.line()
    ages = m.lane_ages(smith, dur, VA["readiness_week"])
    rows = [[s, rate[s], dur[s], rate[s] / dur[s], ages[s],
             1 - m.p_valid(rate[s], ages[s])] for s in smith]
    r.table(["sys", "r /wk", "d day", "r/d", "age wk", "P(invalid)"], rows,
            ["", ".3f", ".0f", ".4f", ".1f", ".4f"])
    r.line()
    lin = sum(rate[s] * ages[s] for s in smith)
    r.kv("linearised sum of r*age (smith order)", lin, ".5f")
    r.kv("exact sum of 1-exp(-r*age)", m.expected_invalid(smith, rate, dur),
         ".5f")
    r.kv("stale share at 0.05 per week for 2 weeks (Ch 63 law)",
         1 - m.p_valid(0.05, 2.0), ".5f")
    if MAIN:
        r.save(c.out("l_valid"))
    return smith


if __name__ == "__main__":
    evidence()
    validity()
