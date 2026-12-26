"""Hand-checked tests of homayoun.decay (pure helpers only; nothing is written)."""
import math

import numpy as np
import pytest

from homayoun import decay as d


def test_lam_and_half():
    assert d.lam(10.0) == pytest.approx(math.log(2) / 10.0)
    assert d.decay_factor(10.0, 10.0) == pytest.approx(0.5)
    assert d.decay_factor(30.0, 10.0) == pytest.approx(0.125)
    with pytest.raises(ValueError):
        d.lam(0.0)


def test_correct_to_inverts_decay():
    a = d.decay(1000.0, 37.0, 110.0)
    assert d.correct_to(a, 37.0, 110.0) == pytest.approx(1000.0)


def test_chain_factor_by_hand():
    # two half-lives of delay and two 50 % steps -> 1/4 * 1/4 = 1/16
    st = [d.Stage("a", 10.0, 0.5), d.Stage("b", 10.0, 0.5)]
    assert d.chain_factor(st, 10.0) == pytest.approx(1 / 16)
    assert d.back_calculate(1.0, st, 10.0) == pytest.approx(16.0)
    rows = d.chain_table(16.0, st, 10.0)
    assert rows[-1][1] == pytest.approx(20.0)
    assert rows[-1][2] == pytest.approx(1.0)


def test_chain_rejects_bad_yield():
    with pytest.raises(ValueError):
        d.chain_factor([d.Stage("x", 1.0, 1.2)], 10.0)


def test_decay_corrected_yield():
    # 40 % out after one half-life -> 80 % decay corrected
    assert d.decay_corrected_yield(40.0, 100.0, 5.0, 5.0) == pytest.approx(0.8)


def test_daughter_limits_and_tmax():
    l1, l2 = math.log(2) / 66.0, math.log(2) / 6.0      # 99Mo / 99mTc in h
    tm = d.t_max_daughter(l1, l2)
    # derivative of A2 is zero at t_max
    eps = 1e-4
    a = lambda t: d.daughter_activity(1.0, l1, l2, t)
    assert (a(tm + eps) - a(tm - eps)) / (2 * eps) == pytest.approx(0.0, abs=1e-8)
    # transient equilibrium ratio reached at long times
    t = 200.0
    assert a(t) / d.decay(1.0, t, 66.0) == pytest.approx(d.equilibrium_ratio(l1, l2), rel=1e-6)
    # branching scales linearly
    assert d.daughter_activity(1.0, l1, l2, 10.0, b=0.5) == pytest.approx(0.5 * a(10.0))
    # equal constants: limiting form is continuous
    l = 0.1
    near = d.daughter_activity(1.0, l * (1 + 1e-7), l, 3.0)
    assert d.daughter_activity(1.0, l, l, 3.0) == pytest.approx(near, rel=1e-5)


def test_secular_equilibrium():
    l1, l2 = 1e-6, 1.0
    assert d.daughter_activity(1.0, l1, l2, 50.0) == pytest.approx(1.0, rel=1e-4)


def test_equilibrium_ratio_rejects_no_equilibrium():
    with pytest.raises(ValueError):
        d.equilibrium_ratio(1.0, 0.5)


def test_bateman_analytic_matches_matrix():
    lams = [0.3, 0.1, 0.02]
    t = np.linspace(0, 50, 11)
    a = d.bateman_analytic(lams, 1e6, t, branch=[0.9, 1.0])
    m = d.bateman_matrix(lams, [1e6, 0, 0], t, branch=[0.9, 1.0])
    assert np.allclose(a, m, rtol=1e-9, atol=1e-6)


def test_bateman_two_member_matches_daughter_formula():
    l1, l2 = 0.05, 0.4
    n = d.bateman_analytic([l1, l2], 1000.0, 7.0)
    a2 = n[1] * l2
    assert a2 == pytest.approx(d.daughter_activity(1000.0 * l1, l1, l2, 7.0))


def test_bateman_analytic_rejects_equal_constants():
    with pytest.raises(ValueError):
        d.bateman_analytic([0.1, 0.1], 1.0, 1.0)
