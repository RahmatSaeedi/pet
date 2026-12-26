"""Chapter 66: every formula against a hand calculation, and the six-field hand-over schema."""
import json
import math
import os

import pytest

from homayoun.chapters import load

c = load(66, "common")
m = load(66, "model")
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _handover(n):
    path = os.path.join(HERE, "ch%d" % n, "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def test_weibull_mttf_hand():
    # eta Gamma(1 + 1/k) with k = 2.5: Gamma(1.4) = 0.887264
    assert m.mttf_weibull(10000.0, 2.5) == pytest.approx(8872.64, rel=1e-5)


def test_age_cost_rate_at_5000_h():
    # (R + cf (1 - R)) / integral R: R = exp(-0.5**2.5) = 0.83797, integral about 4759.96 h
    r = m.weib_r(5000.0, 10000.0, 2.5)
    assert r == pytest.approx(0.83797, abs=1e-5)
    assert m.age_cost_rate(5000.0, 10000.0, 2.5, 8.0) * 1000 == pytest.approx(0.4484, abs=1e-4)


def test_optimum_satisfies_stationarity_and_beats_run_to_failure():
    T, cost = m.age_opt(10000.0, 2.5, 8.0)
    assert T == pytest.approx(3925.5, abs=0.1)
    assert abs(m.optimum_condition(T, 10000.0, 2.5, 8.0)) < 1e-6
    assert cost < m.run_to_failure_rate(10000.0, 2.5, 8.0)


def test_constant_hazard_has_no_interior_optimum():
    # h * integral R = F exactly for k = 1, so the condition G = 1/(cf-1) never holds
    for T in (500.0, 5000.0, 20000.0):
        g = m.optimum_condition(T, 10000.0, 1.0, 8.0) + 1.0 / 7.0
        assert g == pytest.approx(0.0, abs=1e-6)


def test_inherent_availability_hand():
    assert m.a_inherent(40.0, 1.2) == pytest.approx(40.0 / 41.2, rel=1e-12)


def test_two_unit_chain_one_crew_hand():
    # R first; hand elimination gives pi = (0.950147, 0.035191, 0.009853, 0.004809)
    lR, mR, lT, mT = 1 / 60.0, 1 / 2.5, 1 / 20.0, 1 / 0.2
    pi = m.steady(m.chain_generator([lR, lT], [mR, mT], 1, [0, 1]))
    assert pi == pytest.approx([0.950147, 0.035191, 0.009853, 0.004809], abs=1e-6)
    assert sum(pi) == pytest.approx(1.0)


def test_chain_with_enough_crews_is_the_product():
    lam, mu = [1 / 60.0, 1 / 20.0], [1 / 2.5, 1 / 0.2]
    pi = m.steady(m.chain_generator(lam, mu, 2, [0, 1]))
    assert m.avail_of(pi, [0, 1]) == pytest.approx(m.a_inherent(60, 2.5) * m.a_inherent(20, 0.2), rel=1e-12)


def test_rpn_and_ranks():
    r = m.rpn([6, 8], [6, 2], [3, 6])
    assert r == [108, 96]
    assert m.ranks(r) == [1, 2]
    # D -> D squared reverses the pair (36/16 = 2.25 < 36/9 = 4)
    assert m.ranks(m.rpn([6, 8], [6, 2], [9, 36])) == [2, 1]


def test_rcm_decision_logic():
    assert m.rcm_task(True, 0, 0, False) == "failure-finding"
    assert m.rcm_task(False, 0, 45, True) == "on-condition"
    assert m.rcm_task(False, 1, 0, False) == "redesign-or-restore"
    assert m.rcm_task(False, 0, 0, False) == "run-to-failure"


def test_failure_finding_unavailability_is_read_not_rebuilt():
    """Chapter 66 publishes ff_unavail (Chapter 67 imports it) but NOT the optimum.

    The interval is Chapter 38's published key; this chapter must not republish it, and the
    inputs it reads by name must still be the ones behind that key.
    """
    lam, t = c.COMP["sensor_per_h"], c.TEST["test_downtime_h"]
    key = _handover(38)["standby.test_interval_opt_h"]["value"]
    assert key == pytest.approx(math.sqrt(2 * t / lam), abs=1e-6)
    assert m.ff_unavail(lam, key, t) == pytest.approx(math.sqrt(2 * lam * t), rel=1e-12)
    assert "rcm.failure_finding_interval_h" not in _handover(66)
    assert not any(k.startswith("rcm.") for k in _handover(66)), "the interval is Chapter 38's"


def test_first_passage_moments_hand():
    mean, var = m.fpt_mean_var(10.0, 0.05, 0.30)
    assert mean == pytest.approx(200.0)
    assert var == pytest.approx(7200.0)


def test_ebo_identity_and_hand_value():
    mu = 1.08
    for S in range(0, 6):
        gap = m.ebo(S, mu) - m.ebo(S + 1, mu)
        p_more = 1 - sum(math.exp(-mu) * mu ** k / math.factorial(k) for k in range(S + 1))
        assert gap == pytest.approx(p_more, rel=1e-9)
    assert m.ebo(3, mu) == pytest.approx(0.030365, abs=1e-6)


def test_greedy_stock_respects_budget():
    S, spent = m.greedy_stock([0.5, 1.0, 2.0], [10, 20, 5], 60)
    assert spent <= 60 and all(s >= 0 for s in S)


def test_ols_line_exact_data():
    a, b, s2, tb, sxx = m.ols_line([0, 1, 2], [1, 3, 5])
    assert (a, b) == pytest.approx((1.0, 2.0)) and s2 == pytest.approx(0.0, abs=1e-24)
    assert tb == 1.0 and sxx == 2.0


def test_coverage_probability_and_headcount_hand():
    assert m.p_at_least(2, 1, 0.85) == pytest.approx(1 - 0.15 ** 2)
    assert m.p_at_least(2, 2, 0.85) == pytest.approx(0.7225)
    assert [m.min_headcount(k, 0.15, 0.99) for k in (1, 2, 3)] == [3, 5, 6]


def test_refresher_interval_and_mean_proficiency():
    T = m.refresher_interval(0.95, 0.70, 1500.0)
    assert T == pytest.approx(458.1, abs=0.1)
    mean = (0.95 - 0.70) / math.log(0.95 / 0.70)
    assert mean == pytest.approx(0.8186, abs=1e-4)


def test_poisson_chi2_bound_hand():
    # n = 3 failures in 100800 h: 13.362 / 201600 and 2.204 / 201600
    assert m.mle_rate(3, 100800.0) == pytest.approx(2.976e-5, rel=1e-3)
    assert m.chi2_upper(3, 100800.0, 0.90) == pytest.approx(6.628e-5, rel=1e-3)
    assert m.chi2_lower(3, 100800.0, 0.90) == pytest.approx(1.093e-5, rel=1e-3)
    assert m.chi2_upper(0, 1.0, 0.90) == pytest.approx(math.log(10.0), rel=1e-9)


def test_register_group_is_all_tag_c():
    import yaml
    path = os.path.join(HERE, "..", "data", "register.d", "ch66.yml")
    with open(path, encoding="utf-8") as fh:
        reg = yaml.safe_load(fh)
    entries = reg["ops66"] if "ops66" in reg else next(iter(reg.values()))
    assert entries
    keys = [k for k in entries if k != "title_fa"]
    assert len(keys) == 20, sorted(keys)   # puzzle (A-1318) and warning (A-1319) added in the rewrite
    for key in keys:
        assert entries[key]["tag"] == "c", key
        assert str(entries[key]["ledger"]).startswith("A-13"), key


def test_handover_six_field_schema():
    path = os.path.join(HERE, "ch66", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    assert len(d) == 28, sorted(d)        # 29 minus rcm.failure_finding_interval_h (Chapter 38 owns it)
    for key, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, key
        assert v["tag"] in ("a", "b", "c", "m"), key
        for f in ("note", "source", "retrieved"):
            assert v[f], (key, f)
        assert math.isfinite(v["value"]), key


def test_validation_rows_carry_label_and_sampling_scale():
    path = os.path.join(HERE, "ch66", "expected", "checks.json")
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    labels = {"independent", "consistency", "re-run", "same model, exact vs approximation"}
    for row in d["rows"]:
        assert row[5] in labels, row[0]
        if "se" in row[8]:                      # a sampling row prints its history count and standard error
            assert row[8].startswith("n ") and ", se " in row[8], row[0]


def test_puzzle_lists_have_one_mean_and_three_answers():
    """the count a reader makes by hand: failures before 60 d over days run, 250 working days a year"""
    P = c.A("puzzle")
    got = {}
    for name, ages in P["ages"].items():
        assert sum(ages) == 1200 and len(ages) == 10
        n, d = sum(a < 60 for a in ages), sum(min(a, 60) for a in ages)
        got[name] = (n, d, 250.0 * n / d)
    assert got["washer"][:2] == (0, 600)
    assert got["card"][:2] == (4, 473)
    assert got["valve"][:2] == (6, 316)
    assert got["card"][2] == pytest.approx(2.114, abs=1e-3)
    assert got["valve"][2] == pytest.approx(4.747, abs=1e-3)


def test_wait_with_one_spare_hand():
    # W1 = L - (1 - exp(-d L)) / d with d = 0.0125 per day and L = 30 d
    assert 30 - (1 - math.exp(-0.375)) / 0.0125 == pytest.approx(4.983, abs=1e-3)


def test_wall_line_through_the_printed_values():
    a, b, *_ = m.ols_line([0, 5, 10, 15, 20], [2.08, 1.94, 1.78, 1.74, 1.57])
    assert abs(-b - 0.0244) < 1e-9 and abs(a - 2.066) < 1e-9
    assert abs((a - 1.2) / -b - 35.49) < 0.01


def test_inherent_availability_strict_hand():
    assert abs(m.a_inherent(40.0, 0.72) - 0.98232) < 1e-5
