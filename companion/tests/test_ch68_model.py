"""Chapter 68 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(68, "model")


def test_geometric_series_matches_loop():
    p, lam, tc, toff, k = 1.0e-10, 4.1e-9, 3.5e6, 6.0e5, 50
    exact = m.cycles_growth(p, lam, tc, toff, k)
    loop = m.cycles_growth_loop(p, lam, tc, toff, k)
    assert abs(exact / loop - 1.0) < 1e-12
    # lambda -> 0: N_K -> p K T_c
    tiny = m.cycles_growth(p, 1e-30, tc, toff, k)
    assert abs(tiny / (p * k * tc) - 1.0) < 1e-9


def test_target_used_up():
    p, lam, tc, toff, k, u, b = 1.0e-10, 4.1e-9, 3.5e6, 6.0e5, 50, 3.0e-10, 2.0e-10
    assert abs(m.cycles_growth_used(p, lam, tc, toff, k, u, b) / m.cycles_growth_used_loop(p, lam, tc, toff, k, u, b) - 1.0) < 1e-10
    # no use and no burning: the old series
    assert abs(m.cycles_growth_used(p, lam, tc, toff, k, 1e-25) / m.cycles_growth(p, lam, tc, toff, k) - 1.0) < 1e-9
    # without outage the closed form of the lesson
    t = k * tc
    lesson = p * (math.exp(-u * t) - math.exp(-lam * t)) / (lam - u)
    assert abs(m.cycles_growth_used(p, lam, tc, 0.0, k, u) / lesson - 1.0) < 1e-9


def test_decay_half_life():
    lam = m.lam_of(100.0)
    assert abs(m.remaining(lam, 100.0) - 0.5) < 1e-12
    assert abs(m.remaining(lam, 200.0) - 0.25) < 1e-12


def test_sum_of_fractions_and_class():
    s = m.sum_of_fractions({"a": 10.0, "b": 5.0}, {"a": 10.0, "b": 100.0, "c": 1.0})
    assert abs(s - 1.05) < 1e-12
    dec = (1.0, 100.0, 1.0e4)
    assert [m.waste_class(x, dec) for x in (0.5, 1.0, 99.0, 100.0, 9999.0, 1.0e4)] == ["A", "B", "B", "C", "C", "D"]


def test_volume_and_depth():
    assert abs(m.waste_volume_m3(1200.0, 8.03, 0.30) - 1200.0 / (8.03 * 1000.0 * 0.30)) < 1e-15
    d = m.depth_to_reference(2593.0, 1.0, 5.21)
    assert abs(d - 5.21 * math.log(2593.0)) < 1e-12
    assert m.depth_to_reference(0.5, 1.0, 5.21) == 0.0


def test_sinking_fund_and_balance():
    p = m.sinking_payment(1.0, 0.05, 40.0)
    assert abs(p - 0.05 / (1.05 ** 40 - 1.0)) < 1e-15
    assert abs(m.fund_balance(p, 0.05, 40.0) - 1.0) < 1e-12
    assert abs(m.sinking_payment(2.0, 0.0, 40.0) - 0.05) < 1e-15


def test_lognormal_and_records():
    assert abs(m.lognormal_quantile_factor(0.35, 1.2816) - math.exp(0.35 * 1.2816)) < 1e-15
    assert abs(m.log_uniform_sigma(100.0, 2000.0) - math.log(20.0) / math.sqrt(12.0)) < 1e-15
    s1 = m.posterior_sigma(0.8648, 0.15, 1)
    assert abs(1.0 / s1 ** 2 - (1.0 / 0.8648 ** 2 + 1.0 / 0.15 ** 2)) < 1e-9
    assert abs(m.survival(0.01, 40.0) - 0.99 ** 40) < 1e-15
    assert abs(m.survival_copies(0.5, 2) - 0.75) < 1e-15


def test_survey_formulas():
    assert abs(m.survey_mean_limit(0.6, 16, 1.645) - (1.0 + 1.645 * 0.6 / 4.0)) < 1e-15
    assert m.samples_needed(0.6, 1.645, 0.75) == 9
    assert m.samples_needed(0.6, 1.645, 0.90) == 79


def test_handover_schema():
    path = os.path.join(ROOT, "companion", "ch68", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert d
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k


def test_stone_wall_theorem():
    """Work that never becomes smaller looks cheaper after waiting exactly when the guard costs less than the rate."""
    z = load(68, "l_twowalls")
    for r in (0.01, 0.03, 0.08):
        for t in (5.0, 30.0, 90.0):
            for k in (0.5, 0.99, 1.01, 2.0):
                assert (z.bill(1.0, k * r, r, t) < 1.0) == (k < 1.0)


def test_share_left_is_independent_of_length():
    z = load(68, "l_twowalls")
    a = [z.depth(z.CO, z.EU, x, 30.0) / z.depth(z.CO, z.EU, x, 0.0) for x in (5.21, 11.0, 15.0)]
    assert max(a) - min(a) < 1e-12
    assert 0.82 < a[0] < 0.84
    assert z.depth(z.CO59, z.EU59, z.L59, 30.0) == 0.0


def test_choice_in_years_of_waiting():
    d = load(68, "l_design")
    assert abs(m.remaining(math.log(2.0) / 5.271, 5.271 * math.log2(10.0)) - 0.1) < 1e-12
    z = load(68, "l_twowalls")
    t = d.wait_for(d.S0 / 10.0)
    assert abs(z.index(z.CO, z.EU, t) / z.index(z.CO, z.EU, 0.0) - 0.1) < 1e-9
