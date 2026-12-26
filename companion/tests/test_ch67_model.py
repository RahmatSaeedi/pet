"""Chapter 67 model tests: every formula checked against a hand calculation, and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(67, "model")


def test_allocation_hand():
    # two grades, both active: ln mu = (sum n ln w - E/tau)/sum n; e_g = tau (ln w_g - ln mu)
    w, n, tau, E = [100.0, 10.0], [1, 2], 5.0, 100.0
    e, mu, act = m.allocate(w, n, tau, E)
    ln_mu = (math.log(100) + 2 * math.log(10) - 20) / 3
    assert abs(math.log(mu) - ln_mu) < 1e-12
    assert abs(n[0] * e[0] + n[1] * e[1] - E) < 1e-9
    # equal exposure per active item
    assert abs(w[0] * math.exp(-e[0] / tau) - w[1] * math.exp(-e[1] / tau)) < 1e-9
    # tau ln(w1/w2) difference
    assert abs((e[0] - e[1]) - tau * math.log(10)) < 1e-9


def test_allocation_inactive_grade():
    e, mu, act = m.allocate([1000.0, 30.0, 1.0], [2, 10, 60], 10.0, 300.0)
    assert act == [0, 1] and e[2] == 0.0 and mu > 1.0


def test_p_wrong_side_and_decades():
    s = math.log(3)
    assert abs(m.p_wrong_side(1.0, 1.0, s) - 0.5) < 1e-12
    d = 1.6448536269514722 * s / math.log(10)
    assert abs(m.p_wrong_side(10 ** d, 1.0, s) - 0.05) < 1e-9


def test_grade_of():
    assert [m.grade_of(x, [1.0, 100.0]) for x in (0.5, 1.0, 50.0, 100.0, 5000.0)] == [2, 1, 1, 0, 0]


def test_nested_violations():
    assert m.nested_violations([[0, 1, 2], [0, 1], [0]]) == []
    assert m.nested_violations([[0, 1, 2], [0, 1], [0, 3]]) == [(0, 2, [3]), (1, 2, [3])]
    assert m.element_instances([[0, 1], [0]], [2, 3]) == 2 * 2 + 3 * 1


def test_mean_effectiveness_hand():
    # lam T = 0.6: (1 - e^-0.6)/0.6 = 0.45119/0.6 = 0.75198
    assert abs(m.mean_effectiveness(0.3, 2.0) - (1 - math.exp(-0.6)) / 0.6) < 1e-15
    assert abs(m.mean_effectiveness(0.3, 2.0) - 0.75198) < 1e-5
    # small lam T: 1 - m ~ lam T / 2
    assert abs((1 - m.mean_effectiveness(1e-4, 1.0)) - 0.5e-4) < 1e-8
    T = m.interval_for_target(0.3, 0.8)
    assert abs(m.mean_effectiveness(0.3, T) - 0.8) < 1e-9


def test_best_interval_vs_formula():
    T = m.best_interval(0.3, 4.0, 20.0)
    assert T > math.sqrt(2 * 4.0 / (0.3 * 20.0))      # the linear loss overstates, so the true optimum is longer
    assert abs(T - 1.31395) < 1e-4


def test_conflicts():
    assert abs(m.p_no_conflict(10, 0.1) - 0.9 ** 10) < 1e-15
    tot, found, left = m.rework_effort(36.0, 0.5, [1, 3, 10, 30])
    assert abs(found[0] - 18.0) < 1e-12 and abs(left - 2.25) < 1e-12
    assert abs(tot - (18 * 1 + 9 * 3 + 4.5 * 10 + 2.25 * 30)) < 1e-12


def test_transitive_share_and_cycle():
    assert m.transitive_share(3) == 6 / 8
    assert m.transitive_share(4) == 24 / 64
    assert m.find_cycle(list("ABC"), [("A", "B"), ("B", "C"), ("C", "A")]) is not None
    assert m.find_cycle(list("ABC"), [("A", "B"), ("B", "C"), ("A", "C")]) is None


def test_form_flow_hand():
    d = m.form_flow(100, 0.1, 0.5, 0.05, 0.6)
    assert abs(d["true"] - 10) < 1e-12
    assert abs(d["flagged"] - (10 * 0.5 + 90 * 0.05)) < 1e-12
    assert abs(d["escape"] - 0.5 * 0.4) < 1e-12
    assert abs(d["precision"] - 5 / 9.5) < 1e-12


def test_band_sum_crosses_edge():
    assert m.band_of(0.45, [1.0, 100.0]) == 2 and m.band_of(1.10, [1.0, 100.0]) == 1


def test_roster_hand():
    assert abs(m.p_role_filled(0.85, 3) - (1 - 0.15 ** 3)) < 1e-15
    # two of three at a = 0.5: 3/8 + 1/8
    assert abs(m.p_role_filled(0.5, 3, 2) - 0.5) < 1e-15
    assert m.n_for_role(0.85, 0.99, 1) == 3


def test_tree_times_hand():
    # N = 4, b = 2: parties 1, 2 are called by 0 at 1, 2; party 3 is the first child of 1 -> 1 + 1 = 2
    t = m.tree_times(4, 2, 1.0)
    assert t == [0.0, 1.0, 2.0, 2.0]
    assert m.greedy_last(24, None, 2.0) == 10.0
    assert m.greedy_last(8, None, 1.0) == 3.0
    assert abs(m.retry_success(0.9, 2) - 0.99) < 1e-15


def test_cover_hand():
    assert abs(m.expected_random_cover(10, 3, 1) - 3.0) < 1e-12
    assert abs(m.p_all_covered_random(4, 2, 1) - 0.0) < 1e-12
    # K = 3, m = 2, n = 2: P(all three touched) = 1 - 3 (1/3)^2 + 0 = 2/3 (a pair of 2-subsets covers 3 iff they differ)
    assert abs(m.p_all_covered_random(3, 2, 2) - 2.0 / 3.0) < 1e-12
    assert m.exact_min_cover(range(4), [[0, 1], [2], [1, 2, 3]]) == [0, 2]


def test_calendar_hand():
    assert m.lcm_all([2, 3, 6]) == 6
    assert max(m.loads([2, 3, 6], [1, 2, 6], [0, 0, 0], 6)) == 9.0
    off, ld = m.level_offsets([2, 3, 6], [1.0, 2.0, 6.0])
    assert max(ld) <= 9.0


def test_learn_hand():
    assert abs(m.backlog_fixed_point(6.0, 0.55, 0.15) - 6.0 / (0.55 * 0.85)) < 1e-12
    B = m.backlog_series(6.0, 0.55, 0.15, 0.0, 200)
    assert abs(B[-1] - m.backlog_fixed_point(6.0, 0.55, 0.15)) < 1e-9
    assert abs(m.overdue_share(0.5, 2) - 0.25) < 1e-15


def test_chapter63_factor_is_the_same():
    with open(os.path.join(ROOT, "companion", "ch63", "expected", "handover.json"), encoding="utf-8") as fh:
        f63 = json.load(fh)["closure.factor_per_round"]["value"]
    assert abs((1 - 0.55 * (1 - 0.15)) - f63) < 1e-12


def test_raci_and_pairs():
    rows = ["AIR", "ARC"]
    assert m.raci_check(rows) == ([], [])
    assert m.raci_check(["AAI"])[0] == [(0, 2)]
    # function 0: orgs 0 and 2 execute/consult each other; function 1: orgs 0, 1 (A, R) and 2 (C)
    assert m.implied_pairs(["AIR"]) == [(0, 2)]
    assert m.implied_pairs(["ARC"]) == [(0, 1), (0, 2), (1, 2)]
    assert m.pair_count(7) == 21


def test_relay_hand():
    assert abs(m.p_intact(0.05, 8, 4) - 0.95 ** 32) < 1e-15
    assert abs(m.p_intact(0.05, 8, 4, 0.8) - 0.99 ** 32) < 1e-15


def test_fsm_hand():
    S = ["a", "b", "c"]
    E = ["x", "y"]
    table = [[1, -1], [2, 0], [-1, 0]]
    r = m.fsm_checks(S, E, ["p", "p", "q"], table)
    assert len(r["defined"]) == 4 and len(r["undefined"]) == 2 and r["unreachable"] == []
    assert r["handovers"] == [(1, 0, 2), (2, 1, 0)]
    r2 = m.fsm_checks(S, E, ["p", "p", "p"], [[1, -1], [-1, -1], [-1, -1]])
    assert r2["unreachable"] == [2] and r2["cannot_return"] == [1, 2]


def test_joint_cover_hand():
    # three organisations, all three pairs needed, rooms of at most three: one exercise
    k, cost, path = m.joint_min_cover(3, [(0, 1), (0, 2), (1, 2)], 3, 10.0, 3.0, "count")
    assert k == 1 and path == [(0, 1, 2)] and cost == 19.0
    k2, c2, p2 = m.joint_min_cover(3, [(0, 1), (0, 2), (1, 2)], 2, 10.0, 3.0, "count")
    assert k2 == 3


def test_register_group_present():
    from homayoun import data
    assert data.reg("govern67.mc")["seed"] == 67
    assert data.entry("govern67.grading")["ledger"] == "A-1320"


def test_handover_schema_and_tags():
    p = os.path.join(ROOT, "companion", "ch67", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        h = json.load(fh)
    assert len(h) >= 20
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert isinstance(v["value"], float) and math.isfinite(v["value"]), k
    # every key is the book's own arithmetic from teaching inputs
    assert all(v["tag"] == "m" for v in h.values())
    assert "learn.closing_factor" not in h  # Chapter 63 owns closure.factor_per_round
    assert h["interface.expected_conflicts"]["value"] == 36.0
    assert h["joint.minimum_exercises"]["value"] == 4.0
    assert h["notify.last_arrival_dynamic"]["value"] == 10.0


FIVE = [(0, 1, 2, 3), (0, 1, 2, 4), (0, 1, 5, 6), (2, 3, 5, 6), (3, 4, 5, 6)]
SEVEN = [(0, 1, 2, 3), (0, 1, 4, 5), (0, 2, 4, 6), (0, 3, 5, 6), (1, 2, 5, 6), (1, 3, 4, 6), (2, 3, 4, 5)]


def _counts(rooms):
    from itertools import combinations
    n = {p: 0 for p in combinations(range(7), 2)}
    for r in rooms:
        for p in combinations(sorted(r), 2):
            n[p] += 1
    return n


def test_puzzle_plans_by_hand_count():
    assert min(_counts(FIVE).values()) == 1
    assert set(_counts(SEVEN).values()) == {2}
    lost = [sum(v == 0 for v in _counts(FIVE[:i] + FIVE[i + 1:]).values()) for i in range(5)]
    assert lost == [2, 3, 4, 2, 3]


def test_four_exercises_are_not_enough():
    from itertools import combinations
    rooms = [set(combinations(r, 2)) for r in combinations(range(7), 4)]
    assert max(len(a | b | c | d) for a, b, c, d in combinations(rooms, 4)) < 21


def test_forced_meetings():
    # 5 and 5 of 10 can avoid each other; 6 and 5 cannot
    assert m.forced_meetings(5, 5, 10) == 0 and m.forced_meetings(6, 5, 10) == 1
    assert m.forced_meetings(9, 7, 12) == 4


def test_always_collide_against_enumeration():
    for p in range(2, 13):
        for q in range(2, 13):
            brute = all(any(t % p == 0 and t % q == s for t in range(p * q)) for s in range(q))
            assert m.always_collide(p, q) == brute == (math.gcd(p, q) == 1)


def test_best_k_and_majority_cycle():
    # Phi(-z) = 1/21 gives z = 1.6684; factor exp(z ln 3)
    assert abs(m.best_k(20.0, 1.0, math.log(3)) - math.exp(1.6684 * math.log(3))) < 0.01
    assert abs(m.best_k(1.0, 1.0, math.log(3)) - 1.0) < 1e-9
    wins = m.majority_wins([(0, 1, 2), (2, 0, 1), (1, 2, 0)])
    assert m.find_cycle([0, 1, 2], wins) is not None


def test_new_handover_keys():
    with open(os.path.join(ROOT, "companion", "ch67", "expected", "handover.json"), encoding="utf-8") as fh:
        h = json.load(fh)
    assert h["joint.exercises_all_pairs"]["value"] == 5.0
    assert h["joint.exercises_all_pairs_twice"]["value"] == 7.0
    assert abs(h["roster.p_all_filled_same_mean"]["value"] - 0.8176) < 1e-3


def _missed(rooms, q):
    s = 1 - (1 - q) ** 2
    return sum(s ** k for k in _counts(rooms).values())


TEN = [(0,) + x for x in ((1, 2, 3), (1, 2, 4), (1, 3, 5), (1, 4, 6), (1, 5, 6), (2, 3, 6), (2, 4, 5), (2, 5, 6), (3, 4, 5), (3, 4, 6))]


def test_ten_with_the_campus_always_present():
    n = _counts(TEN)
    assert {v for p, v in n.items() if 0 not in p} == {2}            # 10 x 3 = 2 x 15
    assert [sum(o in r for r in TEN) for o in range(7)] == [10, 5, 5, 5, 5, 5, 5]  # the manager's own column
    assert min(n.values()) >= 2                                      # one cancelled exercise loses nobody
    z = load(67, "l_puzzle")
    assert [tuple(r) for r in z.TEN] == TEN


def test_six_with_the_campus_always_present():
    # five triples of six organisations never hold all 15 pairs; six do
    from itertools import combinations
    P = [frozenset(combinations(t, 2)) for t in combinations(range(6), 3)]
    assert max(len(frozenset().union(*x)) for x in combinations(P, 5)) < 15
    assert any(len(frozenset().union(*x)) == 15 for x in combinations(P, 6))


def test_absence_turning_points():
    z = load(67, "l_puzzle")
    assert _missed(FIVE, .04) < _missed(z.ROOMS, .04) and _missed(FIVE, .05) > _missed(z.ROOMS, .05)
    assert _missed(SEVEN, .22) < _missed(z.ROOMS, .22) and _missed(SEVEN, .24) > _missed(z.ROOMS, .24)
    assert abs(_missed(TEN, .1) - 0.543) < 1e-3


def test_plan_of_four_for_the_needed_pairs():
    from itertools import combinations
    import yaml
    raci = yaml.safe_load(open(os.path.join(ROOT, "data", "register.d", "ch67.yml"), encoding="utf-8"))
    raci = next(v["matrix"]["value"]["raci"] for v in raci.values() if isinstance(v, dict) and "matrix" in v)
    need = set(m.implied_pairs(raci))
    n = _counts([(0, 1, 2, 3), (0, 1, 5, 6), (0, 2, 4, 5), (2, 3, 4, 6)])
    assert len(need) == 17 and all(n[tuple(p)] for p in need)


def test_two_separate_rounds_against_one_joint():
    for u in (0.1, 0.5, 1.0):
        for s in (0.0, 0.2, 0.5):
            d = (1 - u * s) ** 2 - (1 - u)
            assert d >= -1e-15 and abs(d - (u * (1 - 2 * s) + (u * s) ** 2)) < 1e-15
