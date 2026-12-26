"""Chapter 36 model tests (hand-checked closed forms and the hand-over schema)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(36, "model")


def test_risk_and_equal_risk_line():
    assert abs(m.risk(1e-2, 10.0) - 0.1) < 1e-15
    assert abs(m.iso_risk_frequency(0.1, 10.0) - 1e-2) < 1e-15


def test_saturation_by_hand():
    lam = math.log(2) / 8.0          # half-life 8 time units
    assert abs(m.saturation_fraction(lam, 8.0) - 0.5) < 1e-12
    assert abs(m.saturation_activity(10.0, 0.5, lam, 16.0) - 5.0 * 0.75) < 1e-12


def test_bare_kerma_inverse_square():
    a = m.bare_kerma_rate(1e10, 1e-13, 0.03, 1.0)
    b = m.bare_kerma_rate(1e10, 1e-13, 0.03, 2.0)
    assert abs(a / b - 4.0) < 1e-12


def test_barrier_product_and_levels():
    assert abs(m.retention_product([0.5, 0.1, 0.2]) - 0.01) < 1e-15
    # beta = 0 reduces to the independent product
    assert abs(m.levels_failure([0.1, 0.1], 0.0, 0.5) - 0.01) < 1e-15
    # beta = 1 is the common term alone
    assert abs(m.levels_failure([0.1, 0.1], 1.0, 0.5) - 0.5) < 1e-15


def test_classification_rule():
    assert m.classify(True, "high", False) == 1
    assert m.classify(True, "high", True) == 2
    assert m.classify(False, "high", False) == 2
    assert m.classify(False, "medium", True) == 3
    assert m.classify(False, "low", True) == 0


def test_one_oo_two_and_two_oo_three_limits():
    u = 1e-2
    assert abs(m.one_oo_two_unavail(u, 0.0) - u * u) < 1e-18
    assert abs(m.one_oo_two_unavail(u, 1.0) - u) < 1e-18
    # independent 2oo3: 3u^2(1-u)+u^3
    assert abs(m.two_oo_three_unavail(u, 0.0) - (3 * u * u * (1 - u) + u ** 3)) < 1e-15


def test_standby_series():
    lam, T = 1e-7, 1000.0
    x = lam * T
    ex = m.standby_unavail_exact(lam, T)
    ap = m.standby_unavail_approx(lam, T)
    assert abs(ap / ex - 1.0 - x / 3.0) < 1e-6        # gap -> lam T / 3


def test_worst_single_failure_additive():
    assert m.worst_single_failure_remaining([3.0, 4.0, 5.0]) == 7.0


def test_shielded_fraction_limits():
    assert m.shielded_fraction(0.1, 0.0, [1, 2], [1.5, 2.0]) == 1.0
    f = m.shielded_fraction(0.1, 10.0, [1, 2], [1.5, 2.0])
    assert abs(f - 1.5 * math.exp(-1.0)) < 1e-12      # B(1 mfp) exp(-1)


def test_handover_six_fields_and_tags():
    p = os.path.join(ROOT, "companion", "ch36", "expected", "handover.json")
    h = json.load(open(p, encoding="utf-8"))
    assert len(h) >= 15
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
    assert all(v["tag"] == "m" for v in h.values())    # results, authored


def test_standby_exact_no_cancellation_at_tiny_x():
    # the naive form 1 - (1 - exp(-x))/x returns a NEGATIVE value at 1e-8
    lam, T = 1e-8, 1.0
    ex = m.standby_unavail_exact(lam, T)
    assert ex > 0.0
    assert abs(ex - lam * T / 2.0) < 1e-9
    assert abs(ex / (lam * T / 2.0) - 1.0) < 1e-6


def test_classify_remaining_branches():
    assert m.classify(False, "medium", False) == 3
    assert m.classify(False, "none", True) == 0
    assert m.classify(False, "none", False) == 0
    assert m.classify(True, "medium", False) == 2
    assert m.classify(True, "medium", True) == 2


def test_two_oo_three_with_common_cause_and_partial_levels():
    u, b = 1e-2, 0.1
    q = (1 - b) * u
    want = 3 * q * q * (1 - q) + q ** 3 + b * u
    assert abs(m.two_oo_three_unavail(u, b) - want) < 1e-18
    assert m.two_oo_three_unavail(u, b) > m.two_oo_three_unavail(u, 0.0)
    # 0 < beta < 1: (1-beta) prod + beta p_org
    got = m.levels_failure([0.1, 0.1], 0.25, 0.5)
    assert abs(got - (0.75 * 0.01 + 0.25 * 0.5)) < 1e-15


EXPECTED_KEYS = {
    "graded.power_ratio.reference_over_hrr",
    "graded.i131_inventory.hrr",
    "graded.source_ratio.hrr_i131_over_cyclotron_yardstick",
    "hazard.stored_energy.seconds_of_full_power",
    "hazard.decay_energy_first_minute.over_stored",
    "hazard.bare_element.air_kerma_rate_1m_1d",
    "did.barrier_chain.escape_fraction",
    "did.levels.failure_with_shared_cause_largest_beta",
    "single_failure.three_rods_left.largest_rod_fails",
    "single_failure.subtraction_excess.largest_rod_fails",
    "redundancy.one_oo_two.largest_beta",
    "redundancy.two_oo_three.largest_beta",
    "grace.time_to_boiling_adiabatic",
    "grace.time_to_boiling_adiabatic.equilibrium_core",
    "grace.time_to_boiling_adiabatic.equilibrium_core_and_rack",
    "grace.pool_heat_capacity.seconds_of_full_power",
    "grace.boiloff_depth_from_leftover_energy",
    "selflimit.peak_power.model",
    "selflimit.peak_over_anl",
    "margin.onb_model_over_anl",
    "surveillance.unavailability_exact.longest_interval",
}


def test_handover_exact_keys_and_pinned_values():
    p = os.path.join(ROOT, "companion", "ch36", "expected", "handover.json")
    h = json.load(open(p, encoding="utf-8"))
    assert set(h) == EXPECTED_KEYS
    assert abs(h["graded.power_ratio.reference_over_hrr"]["value"] - 300.0) < 1e-9
    assert abs(h["graded.source_ratio.hrr_i131_over_cyclotron_yardstick"]
               ["value"] / 1.617e5 - 1.0) < 1e-3
    assert "analysis.peak_power.protected_ramp" not in h  # owned by Ch 37 (D-982)
    assert abs(h["surveillance.unavailability_exact.longest_interval"]
               ["value"] / 8.709e-3 - 1.0) < 1e-3
