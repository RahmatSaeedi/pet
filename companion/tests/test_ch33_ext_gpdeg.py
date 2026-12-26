"""Chapter 33 lesson d5 (G-P parameters on their bounds): hand-checked."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

lg = load(33, "l_gpdegeneracy")
m = lg.m

TRUE = (2.0, 1.4, -0.09, 12.0, 0.3)
X = np.array([0.5, 1, 2, 3, 4, 5, 7, 10.0])


def _synthetic():
    return np.asarray(m.gp_buildup(X, *TRUE))


def test_first_order_gain_of_the_tanh_term():
    # tanh(-2) = -0.96403, so 1 + tanh(-2) = 0.03597
    assert 1.0 + math.tanh(-2.0) == pytest.approx(0.03597, abs=1e-5)
    # T(X) = 0.03597 X / Xk to first order when X / Xk is small
    assert lg.tanh_term(1.0, 33.81) == pytest.approx(0.03597 / 33.81,
                                                     rel=0.04)


def test_tanh_term_by_hand_at_ten_mfp():
    # tanh(10 / 33.81 - 2) = -0.9359; (-0.9359 + 0.96403) / 1.96403
    assert lg.tanh_term(10.0, 33.81) == pytest.approx(0.01432, abs=2e-4)
    assert lg.tanh_term(0.0, 33.81) == pytest.approx(0.0, abs=1e-12)


def test_jacobian_column_of_b_at_one_mfp_is_one():
    # B(1) = b exactly, so d ln B / d ln b = 1 at X = 1
    J = lg.scaled_jacobian(TRUE, X, _synthetic())
    assert J[1, 0] == pytest.approx(1.0, abs=1e-6)
    assert J.shape == (8, 5)


def test_singular_values_descend_and_weakest_direction_is_unit():
    s, v = lg.svd_report(TRUE, X, _synthetic())
    assert list(s) == sorted(s, reverse=True)
    assert np.linalg.norm(v) == pytest.approx(1.0, abs=1e-12)
    assert s[-1] / s[0] < 1e-2


def test_pinned_fit_recovers_exact_data_and_chi2_vanishes():
    B = _synthetic()
    p, err = lg.fit_pinned(X, B, TRUE[4], (2.0, 1.3, -0.08))
    assert err < 1e-6
    assert p[4] == TRUE[4]
    assert lg.chi2(p, X, B, np.full(8, 0.01)) < 1e-6


def test_wrong_pinned_d_costs_more_than_the_right_one():
    B = _synthetic()
    rel = np.full(8, 0.001)
    good, _ = lg.fit_pinned(X, B, 0.3, (2.0, 1.3, -0.08))
    bad, _ = lg.fit_pinned(X, B, -2.0, (2.0, 1.3, -0.08))
    assert lg.chi2(bad, X, B, rel) > lg.chi2(good, X, B, rel)


def test_equivalent_family_rule():
    assert lg.equivalent([1.0, 3.0, 6.0]) == [True, True, False]
    assert lg.equivalent([5.0, 5.0], delta=0.0) == [True, True]


def test_iron_pinned_at_its_bound_reproduces_the_free_fit():
    case, B, rel, free, rows = lg.run_case("iron", 1.0)
    pin = dict((k, p) for k, p, _, _ in rows)[-2.0]
    assert free[4] == pytest.approx(-2.0, abs=1e-6)
    assert pin[3] == pytest.approx(free[3], rel=1e-3)
    assert pin[0] == pytest.approx(free[0], rel=1e-4)
