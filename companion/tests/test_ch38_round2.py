"""Chapter 38, round two: staggered tests, the one meaning of beta, the two
left-out dependences, two records compared by counting, and the hand-over
values that must not move."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(38, "model")
c = load(38, "common")
zero = load(38, "l_zero")
bd = load(38, "l_betadata")
tt = load(38, "l_twotrain")
dep = load(38, "l_depend")


def test_common_cause_is_halved_by_staggered_tests():
    x = 2e-6 * 8760
    same, stag = tt.pair(1.0)          # common failures only
    assert abs(same - x / 2) < 1e-15 and abs(stag - x / 4) < 1e-15
    # independent of the formula: down time after a common failure at time s
    # of a half interval is H - s, averaged over s, per interval of length H
    H, n = 0.5, 1000
    mean_down = sum(H - (i + 0.5) * H / n for i in range(n)) / n
    assert abs(mean_down - 0.25) < 1e-9
    s, g = tt.pair(0.1)
    assert abs(s - 9.59e-4) < 1e-6 and abs(g - 4.90e-4) < 1e-6
    assert abs(tt.pair_exact(0.1, True) / g - 1) < 0.01


def test_staggered_monte_carlo_within_its_error():
    for stag in (False, True):
        mc, se = tt.simulate(0.1, stag, 10_000_000, c.rng(77))
        assert abs(mc - tt.pair_exact(0.1, stag)) < 4 * se


def test_exercise_six():
    same, stag = tt.pair(0.05, 1e-6, 4380.0)
    assert abs(same - 1.15e-4) < 1e-6 and abs(stag - 5.8e-5) < 1e-6


def test_beta_is_share_of_one_component():
    # 200 lone events and 10 common ones: component A has 100 + 10 failures
    n1, n2 = 200, 10
    assert abs(bd.to_beta(n2 / (n1 + n2)) - n2 / (n1 / 2 + n2)) < 1e-15
    assert abs(bd.to_alpha2(0.1) - 0.0526) < 1e-4
    for a2, u in ((0.0083, 2.6e-4), (0.0135, 3.6e-4), (bd.to_alpha2(0.1), 10.8e-4)):
        assert abs(m.beta_parallel(0.01, 2, bd.to_beta(a2)) - u) < 0.05e-4


def test_two_dependences_and_keys_unmoved():
    v = dep.results()
    p = c.dhr_p()
    assert abs(v["newcut"] - math.exp(-0.5) * (p["EDG_FTS"] + p["EDG_FTR"]) * p["MAKEUP"]) < 1e-15
    # by hand: the new cut set is almost all of the increase
    assert abs((v["qA"] - v["q_loop"]) / v["newcut"] - 1) < 0.02
    assert round(v["qA"] / v["q_loop"]) == 31 and round(v["fA"] / v["base"]) == 13
    # flow gone: flap and operator are left, plus the unchanged second-circuit part
    assert abs(v["qB"] - (p["FLAP"] * p["OPER"] + v["q_no"])) < 1e-7
    assert round(v["qB"] / v["q_no"]) == 37 and round(v["fB"] / v["base"]) == 22
    with open(os.path.join(ROOT, "companion", "ch38", "expected", "handover.json"), encoding="utf-8") as fh:
        h = json.load(fh)
    old = {"sd.fail_per_demand": 1.300998e-4, "dhr.fail_given_loop": 8.104654e-7,
           "dhr.fail_given_no_loop": 4.691916e-7, "ie.total_per_a": 0.72,
           "end_state.LH_per_a": 4.060199e-7, "end_state.UT_per_a": 9.367187e-5,
           "standby.test_interval_opt_h": 1414.2136}
    assert set(h) == set(old)
    for k, x in old.items():
        assert abs(h[k]["value"] / x - 1) < 1e-6
    for k in ("dhr.fail_given_loop", "dhr.fail_given_no_loop", "end_state.LH_per_a"):
        assert "condition" in h[k]["note"]


def test_two_records_by_counting():
    p = zero.split_tail(11, 1450, 3, 71)
    from scipy.stats import fisher_exact
    assert abs(p - fisher_exact([[3, 68], [11, 1439]], alternative="greater")[1]) < 1e-12
    assert abs(p - 0.0245) < 1e-4
    lo, hi = zero.binom(71, 3)          # TECDOC-1922 prints 0.0116 and 0.106
    assert abs(lo - 0.0116) < 5e-5 and abs(hi - 0.106) < 5e-4


def test_one_failure_interval():
    up, lo = zero.upper(1, 1), zero.lower(1, 1)
    assert abs(math.exp(-up) * (1 + up) - 0.05) < 1e-9 and abs(up - 4.74) < 5e-3
    assert abs(1 - math.exp(-lo) - 0.05) < 1e-9 and abs(lo - 0.051) < 5e-4


def test_event_is_not_component():
    p, mcs = c.small_p(), m.mocus(c.SMALL_TREE, "TOP")
    base = m.exact_mcs(mcs, p)
    ind = m.exact_mcs(mcs, {**p, "PA": 0.0, "PB": 0.0})
    none = m.exact_mcs(mcs, {**p, "PA": 0.0, "PB": 0.0, "CCF": 0.0})
    assert abs(ind / base - 0.97) < 0.002 and abs(none / base - 0.244) < 0.002
    assert abs(none - (p["ELEC"] + p["VA"] ** 2)) < 1e-9
