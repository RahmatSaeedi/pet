"""Chapter 71: every formula against a hand calculation, and the hand-over schema."""
import json
import math
import os

import numpy as np
import pytest

from homayoun.chapters import load

m = load(71, "model")
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.join(os.path.dirname(HERE), "ch71", "expected")


def test_dominance_hand():
    rows = [[10.0, 400.0, 3.0], [6.0, 500.0, 3.0], [6.0, 300.0, 5.0]]
    D = m.dominance_matrix(rows, [-1, -1, 1])
    assert D == [[0, 0, 0], [0, 0, 0], [1, 1, 0]]


def test_equal_rows_do_not_dominate():
    assert not m.pareto_dominates([1, 2], [1, 2], [1, 1])


def test_totals_and_flip_mass_hand():
    S = [[8, 4, 6], [5, 7, 10]]
    w = [0.5, 0.3, 0.2]
    t = m.totals(S, w)
    assert t[0] == pytest.approx(6.4) and t[1] == pytest.approx(6.6)
    d = np.array([3.0, -3.0, 3.0])
    assert m.flip_mass(d, w) == pytest.approx(1.2 / 6.0)


def test_flip_mass_ties_the_totals():
    d = np.array([0.0, 0.0, -4.0, 4.0, 4.0, 4.0, -4.0])
    w = np.array([0.22, 0.20, 0.18, 0.12, 0.10, 0.10, 0.08])
    f = m.flip_mass(d, w)
    w2 = w.copy()
    w2[int(np.argmax(d))] -= f
    w2[int(np.argmin(d))] += f
    assert d @ w2 == pytest.approx(0.0, abs=1e-12)
    assert f == pytest.approx(0.03)


def test_dirichlet_moments_against_sampling():
    alpha = np.array([5.0, 3.0, 2.0])
    d = np.array([1.0, -1.0, 2.0])
    mean, sd = m.dirichlet_linear_moments(alpha, d)
    W = np.random.default_rng(3).dirichlet(alpha, 400000)
    x = W @ d
    assert x.mean() == pytest.approx(mean, abs=3 * sd / math.sqrt(400000))
    assert x.std() == pytest.approx(sd, rel=0.01)


def test_ccf_hand():
    # a = 0.9, beta = 0.1: U = (0.09 * ... ) -> ((1-b)U1)^2 + b U1
    u = (0.9 * 0.1) ** 2 + 0.1 * 0.1
    assert m.two_with_ccf(0.9, 0.1) == pytest.approx(1 - u)


def test_weekly_threshold_inverts_the_parallel_rule():
    a_s = 0.97
    pair = m.two_with_ccf(a_s, 0.10)
    thr = m.reactor_weekly_threshold(a_s, pair)
    assert m.parallel([thr, a_s]) == pytest.approx(pair)


def test_breakeven_hand_two_options():
    # A: capex 0, fixed 1e6/a, var 10; B: capex 0, fixed 2e6/a, var 5 -> equal at 1e6 / 5 = 2e5 doses
    assert m.breakeven_doses(0.0, 1.0, 10.0, 10, 0.0, 2.0, 5.0, 10, 0.05) == pytest.approx(2e5)


def test_route_count():
    routes = {"x": (True, "18O(p,n)"), "y": (True, "176Lu(n,g)"), "z": (False, "(p,n)")}
    assert m.own_count(routes, ["cyclotron"]) == (1, 2)
    assert m.own_count(routes, ["cyclotron", "reactor"]) == (2, 2)


def test_handover_schema():
    H = json.load(open(os.path.join(EXP, "handover.json"), encoding="utf-8"))
    assert len(H) == 13
    for k, v in H.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m") and v["note"] and v["source"] and v["retrieved"], k


def test_checks_use_the_four_labels_only():
    D = json.load(open(os.path.join(EXP, "checks.json"), encoding="utf-8"))
    ok = {"independent", "consistency", "re-run", "same model, exact vs approximation"}
    assert all(r[5] in ok for r in D["rows"])
    for r in D["rows"]:
        if r[5] in ("consistency", "re-run", "same model, exact vs approximation"):
            assert abs(r[6]) < 5e-3, r[0]


# ---------------------------------------------------------------- the puzzle of the rewritten chapter
def test_middle_plan_needs_the_line():
    pz = load(71, "l_puzzle")
    assert pz.best_lead(np.array([[10, 0], [0, 10], [4, 4]], float), 2)[0] < 0
    assert pz.best_lead(np.array([[10, 0], [0, 10], [6, 6]], float), 2)[0] == pytest.approx(1.0, abs=1e-6)


def test_cyclotron_share_exact_against_sampled():
    pz = load(71, "l_puzzle")
    n = 400000
    p = pz.first_share(pz.uniform(n, 7, np.random.default_rng(99)) @ pz.S.T)[1]
    q = pz.exact_cyclotron()
    assert q == pytest.approx(0.0081, abs=5e-5)
    assert abs(p - q) < 4 * math.sqrt(q * (1 - q) / n)
    assert pz.best_lead(pz.S, 1)[0] == pytest.approx(0.5453, abs=1e-3)


def test_burden_keys_follow_chapter_59():
    with open(os.path.join(EXP, "handover.json"), encoding="utf-8") as f:
        h = json.load(f)
    assert h["burden.cyclotron_years_to_zero_removal"]["value"] == pytest.approx(10.65, abs=0.01)
    assert h["burden.cyclotron_activated_concrete_m3"]["value"] == pytest.approx(5.44, abs=0.01)


def _lesson_function(name):
    """One marked function of l_lessons.py; the program itself runs on import, so only the marked lines are taken."""
    with open(os.path.join(os.path.dirname(EXP), "l_lessons.py"), encoding="utf-8") as f:
        s = f.read()
    ns = {"np": np}
    exec(s.split(f"# [start: {name}]")[1].split(f"# [end: {name}]")[0], ns)
    return ns[name]


def test_tie_takes_the_smaller_unavailability():
    tie = _lesson_function("tie")
    pair = 0.81 * 0.05 ** 2 + 0.10 * 0.05
    u = tie(pair, 0.05, 0.02)
    # above the supplier's 0.05 the common part is 0.02 * 0.05, so u = (0.007025 - 0.001) / (0.9604 * 0.05)
    assert u == pytest.approx(0.006025 / 0.04802) and u > 0.05
    # against two unlike suppliers the line ties at the supplier's own value
    assert tie(0.9604 * 0.05 ** 2 + 0.02 * 0.05, 0.05, 0.02) == pytest.approx(0.05)


def test_one_mixture_proves_nothing():
    t_range = _lesson_function("t_range")
    a, b, x = np.array([8.0, 2, 6]), np.array([2.0, 9, 4]), np.array([5.2, 5, 4])
    assert ((a + b) / 2 < x).any()                       # the half mixture fails in a row
    lo, hi = t_range(a, b, x)
    assert (lo, hi) == (pytest.approx(3.2 / 6), pytest.approx(4 / 7))
    assert (0.55 * a + 0.45 * b >= x).all()              # and another one does not
    assert t_range(a, b, [5.2, 5, 5.5]) is None


def test_volume_where_the_cyclotron_passes():
    with open(os.path.join(EXP, "handover.json"), encoding="utf-8") as f:
        v = json.load(f)["rank.doses_a_year_where_B_passes_A.base"]["value"]
    # cost score of buying needed for a tie: the other six rows leave it 0.96 - 0.20 (10 - 5.79) = 0.117 ahead
    pz = load(71, "l_puzzle")
    w = np.array([0.22, 0.20, 0.18, 0.12, 0.10, 0.10, 0.08])
    d = pz.S[0] - pz.S[1]
    other = d @ w - d[1] * w[1]
    assert 0 < other < 0.2 and 11000 < v < 11200


def test_joined_burden_row():
    pz = load(71, "l_puzzle")
    S5 = np.column_stack([pz.S[:, :3], pz.S[:, 3:6].mean(axis=1), pz.S[:, 6]])
    w = np.array([0.22, 0.20, 0.18, 0.12, 0.08])
    assert int(np.argmax(S5 @ (w / w.sum()))) == 2
    w[3] = 0.32
    assert int(np.argmax(S5 @ (w / w.sum()))) == 0
