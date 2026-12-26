"""Chapter 4 model: hand-checked tests (pure functions only; nothing written)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(4, "model")

LN2 = math.log(2)


def test_partial_half_life_and_lambdas():
    assert m.partial_half_life(10.0, 0.25) == pytest.approx(40.0)
    assert sum(m.partial_lambdas(0.3, [0.2, 0.8])) == pytest.approx(0.3)


def toy_scheme():
    # target T = 100 keV; beta 80 % to T, 20 % to U = 300 keV;
    # U -> T with flow 15 (I 10, alpha 0.5), U -> 0 with flow 5
    beta = [(100.0, 80.0), (300.0, 20.0)]
    g = [m.Gamma(200.0, 10.0, 300.0, 100.0, 0.5), m.Gamma(300.0, 5.0, 300.0, 0.0)]
    return beta, g


def test_feeding_three_estimates_agree_on_consistent_scheme():
    beta, g = toy_scheme()
    est = m.feeding_estimates(beta, g, 100.0)
    assert est["inflow"] == pytest.approx(95.0)
    assert est["bypass"] == pytest.approx(95.0)
    assert est["propagated"] == pytest.approx(95.0)       # 80 + 20 * 15/20
    assert m.reach_probability(300.0, 100.0, g) == pytest.approx(0.75)
    assert m.reach_probability(0.0, 100.0, g) == 0.0


def test_tmax_property_and_value():
    l1, l2, b = LN2 / 66.0, LN2 / 6.0, 0.9
    tm = m.t_max_daughter(l1, l2)
    assert tm == pytest.approx(math.log(l2 / l1) / (l2 - l1))
    a2 = m.daughter_activity(1.0, l1, l2, tm, b=b)
    assert a2 == pytest.approx(m.a2_at_tmax(1.0, l1, l2, b))
    assert a2 == pytest.approx(b * math.exp(-l1 * tm))     # A2 = b A1 at t_max


def test_regimes():
    assert m.regime(1.0, 2.0) == "transient"
    assert m.regime(1.0, 500.0) == "secular"
    assert m.regime(2.0, 1.0) == "none"


def test_time_to_fraction_inverts_approach():
    l1, l2 = 0.01, 0.5
    t = m.time_to_fraction(l1, l2, 0.9)
    assert float(m.approach_fraction(l1, l2, t)) == pytest.approx(0.9)
    # secular limit: one daughter half-life -> one half
    assert m.time_to_fraction(0.0, LN2, 0.5) == pytest.approx(1.0)


def test_two_member_forms():
    assert m.two_member_naive(1.0, 2.0, 1.0) == pytest.approx(
        math.exp(-1) - math.exp(-2))
    assert m.two_member_stable(1.0, 2.0, 1.0) == pytest.approx(
        math.exp(-1) - math.exp(-2))
    # equal constants: t e^{-l t}
    assert m.two_member_stable(1.0, 1.0, 2.0) == pytest.approx(2 * math.exp(-2))


def test_matrix_exponential_matches_two_member_bateman():
    l1, l2 = 0.1, 0.7
    mat = m.chain_matrix([l1, l2], [(0, 1, 1.0)])
    n = m.solve_expm(mat, [1.0, 0.0], 3.0)
    assert n[1] == pytest.approx(l1 / (l2 - l1) * (math.exp(-l1 * 3) - math.exp(-l2 * 3)))


def test_source_term_saturation():
    lam = 0.2
    a = m.with_source(m.chain_matrix([lam], []), [5.0])
    n = m.solve_expm(a, [0.0, 1.0], 4.0)
    assert n[0] == pytest.approx(5.0 / lam * (1 - math.exp(-lam * 4.0)))
    assert n[1] == pytest.approx(1.0)


def test_euler_step():
    assert m.euler_stable_step([0.1, 4.0]) == pytest.approx(0.5)


def test_simulate_column_complete_elution():
    l1, l2 = 0.001, 0.5
    el, grid = m.simulate_column(1.0, 0.0, l1, l2, [10.0], 1.0, 20.0)
    assert el[0][1] == pytest.approx(m.daughter_activity(1.0, l1, l2, 10.0))
    # after the elution the daughter regrows from zero
    last = [r for r in grid if r[0] == pytest.approx(20.0)][-1]
    a1_10 = math.exp(-l1 * 10.0)
    assert last[2] == pytest.approx(m.daughter_activity(a1_10, l1, l2, 10.0))


def test_serve_greedy_by_hand():
    b = m.Batch(0.0, 100.0)
    served = m.serve([b], [1.0, 2.0, 3.0], 40.0, 1.0, 0.0)
    assert served == [1.0, 2.0]                 # 40 + 40 <= 100 < 120
    b = m.Batch(0.0, 100.0)
    served = m.serve([b], [0.0, LN2], 40.0, 1.0, 1.0)
    assert served == [0.0]                      # second dose costs 80


def test_plan_day_monotone_in_activity():
    l1, l2 = 1e-6, LN2 / 68.0
    inj = [480.0 + 45.0 * k for k in range(5)]
    counts = []
    for a1 in (300.0, 900.0, 3000.0):
        served, _ = m.plan_day(a1, l1, l2, 0.65, [5.0, 20.0, 15.0], 0.9, 0.95,
                               150.0, inj, [420.0, 540.0])
        counts.append(len(served))
    assert counts == sorted(counts)


def test_useful_life_and_doses():
    assert m.useful_life(100.0, LN2 / 10.0, 25.0) == pytest.approx(20.0)
    assert m.useful_life(10.0, LN2, 25.0) == 0.0
    assert m.doses_one_batch(100.0, 30.0, 1.0, 0.0, 0.0, 10.0) == 3


def test_steady_column_and_ratio():
    assert m.steady_column(1.0, 0.5, 0.0) == pytest.approx(1.0)
    assert m.steady_column(1.0, 0.5, 0.5) == pytest.approx(0.5)
    r = float(m.ratio_growth(1e-4, 0.1, 0.01, 10.0))
    assert m.time_to_ratio(1e-4, r, 0.1, 0.01) == pytest.approx(10.0)


def test_storage_time_single_exponential():
    lam = LN2 / 5.0
    assert m.storage_time([1.0], [lam], 1e-3) == pytest.approx(
        math.log(1e3) / lam, rel=1e-9)
    # an equilibrium pair decays with the parent
    assert m.storage_time([1.0, 1.0], [lam, lam], 0.5) == pytest.approx(5.0)


def test_replacement_cost_by_hand():
    c = m.replacement_cost(1200.0, 6.0, 100.0, 20.0, 50.0, 10.0, 30.0)
    # 2 generators 2400 + 500 + 600 = 3500 per year, 120 patients
    assert c["annual"] == pytest.approx(3500.0)
    assert c["per_patient"] == pytest.approx(3500.0 / 120.0)
    assert c["per_served"] == pytest.approx(2900.0 / 100.0)


# ---- v4 additions (hand-checked) -------------------------------------------

def test_t_max_residual_reduces_to_pure_parent_and_matches_grid():
    l1, l2, b = LN2 / 66.0, LN2 / 6.0, 0.88
    assert m.t_max_residual(l1, l2, b, 1.0, 0.0) == pytest.approx(
        m.t_max_daughter(l1, l2))
    a2_0 = 0.13
    tm = m.t_max_residual(l1, l2, b, 1.0, a2_0)
    f = lambda t: m.daughter_activity(1.0, l1, l2, t, b=b, a2_0=a2_0)  # noqa
    assert f(tm) > f(tm - 0.01) and f(tm) > f(tm + 0.01)
    # a large residual: the daughter only falls
    assert m.t_max_residual(l1, l2, b, 1.0, 5.0) == 0.0


def test_euler_explicit_and_implicit():
    # one member, l h = 0.1: explicit 0.9 per step, implicit 1/1.1
    n = m.euler_chain([1.0], [1.0], 0.1, 10)
    assert n[0] == pytest.approx(0.9 ** 10)
    n = m.euler_chain([1.0], [1.0], 0.1, 10, implicit=True)
    assert n[0] == pytest.approx(1.1 ** -10)
    assert m.amplification(3.0) == pytest.approx(-2.0)   # unstable
    assert m.amplification(3.0, implicit=True) == pytest.approx(0.25)
    # two members, small step: close to Bateman
    l1, l2 = 0.1, 0.7
    n = m.euler_chain([l1, l2], [1.0, 0.0], 1e-3, 3000, implicit=True)
    exact = l1 / (l2 - l1) * (math.exp(-l1 * 3) - math.exp(-l2 * 3))
    assert n[1] == pytest.approx(exact, rel=1e-3)


def test_bateman_coeffs_reproduce_two_and_three_members():
    lams = [0.1, 0.7, 0.3]
    c = m.bateman_coeffs(lams)
    t = 2.5
    n = [sum(c[k][i] * math.exp(-lams[i] * t) for i in range(3)) for k in range(3)]
    ref = m.bateman_analytic(lams, 1.0, t)
    assert n == pytest.approx(list(ref))
    assert c[1][0] == pytest.approx(0.1 / 0.6) and c[1][1] == pytest.approx(-0.1 / 0.6)


def test_eigen_2x2():
    (e1, v1), (e2, v2) = m.eigen_2x2_lower(0.1, 0.7, 0.5)
    mat = np.array([[-0.1, 0.0], [0.05, -0.7]])
    assert mat @ np.array(v1) == pytest.approx(e1 * np.array(v1))
    assert mat @ np.array(v2) == pytest.approx(e2 * np.array(v2))


def test_periodic_ratio_fixed_point_and_secular_limit():
    l1, l2, b, eta, tau = 0.01, 0.5, 1.0, 0.6, 3.0
    r_star, seq = m.periodic_ratio(l1, l2, b, eta, tau, n=200)
    k = l2 / (l2 - l1)
    q = math.exp(-(l2 - l1) * tau)
    assert seq[-1] == pytest.approx(r_star)
    assert r_star == pytest.approx(k * (1 - q) + (1 - eta) * q * r_star)
    # complete elution: plain regrowth
    assert m.periodic_ratio(l1, l2, b, 1.0, tau)[0] == pytest.approx(k * (1 - q))


def test_doses_closed_matches_greedy():
    for a, c0, g in ((1000.0, 158.0, 1.585), (500.0, 100.0, 1.2), (99.0, 100.0, 1.5),
                     (300.0, 100.0, 1.0)):
        greedy, used, k = 0, 0.0, 0
        while used + c0 * g ** k <= a:
            used += c0 * g ** k
            k += 1
        assert m.doses_closed(a, c0, g) == k


def test_fed_amplitudes_match_bateman_and_start_value():
    lp, lm, b, rho = 0.1, 0.004, 0.25, 2e-4
    amps, lams = m.fed_amplitudes(1.0, rho, lp, lm, b)
    assert sum(amps) == pytest.approx(1.0 + rho)          # S(0) unchanged
    t = 50.0
    k = b * lp / (lp - lm)
    direct = math.exp(-lp * t) + rho * math.exp(-lm * t) \
        + k * rho * (math.exp(-lm * t) - math.exp(-lp * t))
    assert sum(a * math.exp(-x * t) for a, x in zip(amps, lams)) == \
        pytest.approx(direct)


def test_breakthrough_with_regrowth_limits():
    k = 1.0002
    assert m.breakthrough_with_regrowth(2e-4, k, 0.0) == pytest.approx(2e-4)
    assert m.breakthrough_with_regrowth(2e-4, k, 60.0) == pytest.approx(1 / k)
    # small times: free-decay growth
    assert m.breakthrough_with_regrowth(2e-4, k, 0.5) == pytest.approx(
        2e-4 * math.exp(0.5), rel=1e-3)
