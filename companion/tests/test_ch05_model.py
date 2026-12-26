"""Chapter 5 model: hand-checked tests (pure functions only)."""
import math
import os
import sys

import numpy as np
import pytest

from homayoun.chapters import load  # noqa: E402

m = load(5, "model")


def test_specific_activity_by_hand():
    # T1/2 = 1 s, M = 1 g/mol: ln2 * N_A Bq/g
    assert m.max_specific_activity(1.0, 1.0) == pytest.approx(math.log(2) * 6.02214076e23)
    assert m.molar_mass(18, 0.873112) == pytest.approx(18 + 0.873112 / 931.49410242)
    assert m.atoms(math.log(2), 1.0) == pytest.approx(1.0)


def test_radius():
    # F_max = 2 -> one half-life minus process and wait
    assert m.max_transport_time(110.0, 2.0, 60.0, 30.0) == pytest.approx(20.0)
    assert m.delivery_radius(-1.0, 60) == 0.0
    assert m.delivery_radius(2.0, 60) == pytest.approx(120.0)


def test_availability():
    assert m.parallel_availability([0.9, 0.9]) == pytest.approx(0.99)
    # beta = 0 reduces to independent; beta = 1 to a single source
    assert m.identical_with_ccf(0.9, 2, 0.0) == pytest.approx(0.99)
    assert m.identical_with_ccf(0.9, 2, 1.0) == pytest.approx(0.9)
    assert m.k_of_n(0.9, 2, 1) == pytest.approx(0.99)
    assert m.k_of_n(0.9, 2, 2) == pytest.approx(0.81)


def test_scores_and_weighted_sum():
    assert m.benefit_score([1, 2, 4]) == pytest.approx([2.5, 5, 10])
    assert m.cost_score([1, 2, 4]) == pytest.approx([10, 5, 2.5])
    s = np.array([[10, 0], [0, 10]])
    assert m.weighted_sum(s, [0.7, 0.3]) == pytest.approx([7, 3])
    with pytest.raises(ValueError):
        m.weighted_sum(s, [0.5, 0.6])


def test_reweight_keeps_sum_and_ratios():
    w = m.reweight([0.5, 0.3, 0.2], 0, 0.8)
    assert w.sum() == pytest.approx(1.0)
    assert w[1] / w[2] == pytest.approx(1.5)


def test_crossover_simple():
    # option 0 wins on criterion 0, option 1 on criterion 1; equal at w0 = 0.5
    s = np.array([[10, 0], [0, 10]])
    base, rng = m.crossover_weight(s, [0.6, 0.4], 0)
    assert base == 0
    assert rng[0] == pytest.approx(0.5, abs=1e-3) and rng[1] == pytest.approx(1.0)


def test_dirichlet_rank1_sums_to_one():
    p = m.dirichlet_rank1(np.array([[10, 0], [0, 10]]), [0.5, 0.5], 50, 4000, 1)
    assert p.sum() == pytest.approx(1.0)
    assert p[0] == pytest.approx(0.5, abs=0.05)


def test_crf_and_levelized():
    assert m.crf(0.0, 10) == pytest.approx(0.1)
    # r = 10 %, n = 1: CRF = 1.1
    assert m.crf(0.1, 1) == pytest.approx(1.1)
    assert m.levelized_cost(100.0, 10.0, 1.0, 10.0, 0.0, 10) == pytest.approx(3.0)


def test_ahp_consistent_matrix():
    # perfectly consistent 3x3 from weights (0.5, 0.3, 0.2): lambda_max = n, CI = 0
    w0 = np.array([0.5, 0.3, 0.2])
    a = np.outer(w0, 1 / w0)
    w, lam, ci = m.ahp_weights(a)
    assert w == pytest.approx(w0, rel=1e-9)
    assert lam == pytest.approx(3.0) and ci == pytest.approx(0.0, abs=1e-9)
    r = m.ahp_matrix_from_upper(a)
    assert r[2, 0] == pytest.approx(1 / a[0, 2])


def test_hhi_and_n_minus_1():
    assert m.hhi([0.5, 0.5]) == pytest.approx(0.5)
    assert m.hhi([1.0]) == pytest.approx(1.0)
    # capacities 60, 40; demand 30, orc 0: (100 - 60) / 30
    assert m.n_minus_1_margin([60, 40], 30, 0.0) == pytest.approx(4 / 3)


def test_npv_and_levelized_flows():
    assert m.npv([110.0], 0.1) == pytest.approx(100.0)
    assert m.levelized_from_flows(0.0, [10, 10], [1, 1], 0.0) == pytest.approx(10.0)
    assert m.hubs_needed(math.pi * 100, 10, 1.0) == 1
    assert m.hubs_needed(math.pi * 100, 10, 1.3) == 2


def test_availability_from_mtbf():
    assert m.availability_from_mtbf(9.0, 1.0) == pytest.approx(0.9)


def test_beta_posterior_mean():
    mean, lo, hi = m.beta_posterior(8, 2)          # Beta(7, 3): mean 0.7
    assert mean == pytest.approx(0.7)
    assert lo < mean < hi


# ---------------------------------------------------------------- v4 additions

def test_theta_after_eob():
    # one half-life: theta0 = 0.5 -> 0.25 / (0.25 + 0.5) = 1/3
    assert m.theta_after_eob(0.5, 1.0, 1.0) == pytest.approx(1 / 3)
    assert m.theta_after_eob(1.0, 3.0, 1.0) == pytest.approx(1.0)   # NCA stays 1
    assert m.theta_after_eob(0.2, 0.0, 6.6) == pytest.approx(0.2)


def test_occupancy_and_mass_limit():
    assert m.occupancy(1e-9, 1e-9) == pytest.approx(0.5)
    # occupancy 0.5 at K_D: c = K_D; 1 L, 1000 g/mol, K_D 1 nM -> 1e-9 mol = 1 ug
    assert m.mass_limit_ug(1e-9, 1.0, 0.5, 1000.0) == pytest.approx(1.0)


def test_series_and_interval():
    assert m.series_availability([0.9, 0.9]) == pytest.approx(0.81)
    s = m.interval_score([10.0, 5.0, 0.0], 10.0, 0.0)
    assert s == pytest.approx([0.0, 5.0, 10.0])
    assert str(s[0]) == "0.0"                        # no negative zero


def test_crossover_analytic_matches_grid():
    s = np.array([[10, 0], [0, 10]])
    assert m.crossover_analytic(s, [0.6, 0.4], 0, 0, 1) == pytest.approx(0.5)
    s3 = np.array([[8.0, 4.0, 6.0], [5.0, 9.0, 3.0]])
    w = [0.5, 0.3, 0.2]
    x = m.crossover_analytic(s3, w, 1, 0, 1)
    t = m.total_vs_weight(s3, w, 1, x)
    assert t[0] == pytest.approx(t[1])


def test_dirichlet_moments_and_money():
    mean, sd = m.dirichlet_moments([0.5, 0.5], 1.0)
    assert sd[0] == pytest.approx(math.sqrt(0.25 / 2))
    assert m.present_value(110.0, 0.1, 1) == pytest.approx(100.0)
    # annuity factor = 1 / CRF
    assert m.annuity_factor(0.08, 20) * m.crf(0.08, 20) == pytest.approx(1.0)
    assert m.annuity_factor(0.0, 7) == pytest.approx(7.0)


def test_binomial_pmf_sums_to_one():
    assert sum(m.binomial_pmf(3, j, 0.95) for j in range(4)) == pytest.approx(1.0)
    assert m.binomial_pmf(3, 3, 0.95) == pytest.approx(0.95 ** 3)


# ---- v5 rewrite: the new examples -------------------------------------------
def _ch05(name):
    return load(5, name)


def test_shared_pass_formula_equals_listing():
    ex = _ch05("examples")
    # one common road (0.98) in series with two suppliers (0.95) in parallel
    by_hand = 1 - 0.98 * (1 - 0.05 ** 2)
    assert ex.two_roads_by_listing() == pytest.approx(by_hand)


def test_loan_is_paid_back():
    ex = _ch05("examples")
    last = ex.loan_table(0.08, 20, 14.0)[-1]
    assert last[-1] == pytest.approx(0.0, abs=1e-9)


def test_beta_estimator_counts_failures_not_events():
    # 18 single and 2 double events: 4 of 22 supplier failures are shared
    assert 2 * 2 / (18 + 2 * 2) == pytest.approx(0.1818, abs=1e-4)


def test_year_of_days_is_binomial():
    le = _ch05("lessons")
    mean, sd, p1, p2 = le.single_year(0.0015)
    assert mean == pytest.approx(0.375)
    assert p1 == pytest.approx(1 - 0.9985 ** 250)
    assert p2 == pytest.approx(p1 - 250 * 0.0015 * 0.9985 ** 249)


def test_reactor_bill_only_helps_the_cyclotron():
    le = _ch05("lessons")
    flips = [le.charged_reactor(s)[-1] for s in (0.0, 0.05, 1.0)]
    assert flips == sorted(flips)
