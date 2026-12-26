r"""Lessons d-trace and d-setcover of Chapter 63.  Raw strings only."""
import itertools
import math
import random

import common as c
import model as m
from homayoun.report import Report

T, V = c.TRC, c.VER
# six requirements: dose behind the wall, entry of the large machine, heat carried away, beam off when the door
# opens, room to inspect the duct, taking the concrete apart
RD = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 1, 0], [0, 0, 0, 0]]     # wall, door, duct, control
DT = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0]]                                             # dose, template, air flow
EXAMINED = [1, 1, 1, 0, 0, 0]


def trace():
    r = Report()
    r.line("d-trace: requirement, document, test (A-1245)")
    RT = m.bool_mul(RD, DT)
    n = len(RD)
    r.kv("requirements with a document", f"{sum(map(any, RD))} of {n}")
    r.kv("documents with a test", f"{sum(map(any, DT))} of {len(DT)}")
    r.kv("requirements with a path to a test", f"{sum(map(any, RT))} of {n}")
    r.kv("requirements really examined", f"{sum(EXAMINED)} of {n}")
    assert all(any(a) or not e for a, e in zip(RT, EXAMINED))
    r.line()
    rnd = random.Random(T["seed"])
    A = m.gen_links(T["n_req"], T["n_design"], T["links_per_req"], rnd)
    B = m.gen_links(T["n_design"], T["n_test"], T["links_per_design"], rnd)
    cov = m.row_cover(m.bool_mul(A, B))
    r.line("a larger list drawn at random: 30 requirements, 24 documents, 20 tests")
    r.kv("with a document, with a path to a test", f"{m.row_cover(A):.3f}, {cov:.3f}")
    r.line()
    qb = T["q_break"]
    r.line("a link breaks with 0.02 per change")
    r.table(["changes", "one link", "two links"], [[k, m.link_survival(qb, k), m.link_survival(qb, 2 * k)] for k in T["n_changes"]],
            [".0f", ".3f", ".3f"])
    r.kv("changes until half of the two-link chains are broken", math.log(0.5) / (2 * math.log(1 - qb)), ".1f")
    r.save(c.out("l_trace"))
    c.publish(tr_cov_rt=cov)


def cover():
    r = Report()
    r.line("d-setcover: the fewest tests that touch every requirement (A-1244)")
    small = [{1, 2, 4, 5}, {1, 2, 3}, {4, 5, 6}]
    g, (k, _) = m.greedy_cover(small, 6), m.exact_cover(small, 6)
    r.kv("six requirements, three tests: greedy, fewest", f"{len(g)}, {k}")
    sets = [set(a) for a in V["activities"]]
    N = V["n_req"]
    G, (K, S) = m.greedy_cover(sets, N), m.exact_cover(sets, N)
    r.kv("24 requirements, 10 activities: greedy, fewest", f"{len(G)}, {K}")
    r.kv("requirements examined once only in the smallest set", len(m.fragile(sets, S[0], N)), ".0f")
    r.line("activities without which no set covers all: " + ", ".join(str(j + 1) for j in range(len(sets))
           if set().union(*[s for i, s in enumerate(sets) if i != j]) != set(range(1, N + 1))))
    r.line()
    r.line("k two-valued options: all combinations, and the fewest trials that show")
    r.line("every pair of values of every two options (Katona; Kleitman and Spencer)")
    r.table(["k", "all", "pairs"], [[k, float(2 ** k), m.min_pairwise_tests(k)] for k in (3, 4, 5, 10, 20, 30)], [".0f", ".0f", ".0f"])
    for k in (3, 4, 5):
        assert m.min_tests_bruteforce(k) == m.min_pairwise_tests(k)
    tried = math.comb(32, 5)
    good = sum(m.covered_t([[(v >> j) & 1 for j in range(5)] for v in S5], 5, 2) == m.pair_count(5) for S5 in itertools.combinations(range(32), 5))
    r.kv("five options: sets of five trials tried, that cover all pairs", f"{tried}, {good}")
    assert good == 0
    TT, kk = m.katona_tests(6)
    assert kk == 10 and m.covered_t(TT, 10, 2) == m.pair_count(10)
    r.kv("ten options: six trials built, pairs of values covered", f"{len(TT)}, {m.covered_t(TT, 10, 2)} of {m.pair_count(10)}")
    r.save(c.out("l_setcover"))
    c.publish(sc_greedy=len(G), sc_exact=K)


if __name__ == "__main__":
    trace()
    cover()
