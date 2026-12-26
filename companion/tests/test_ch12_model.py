"""Chapter 12 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(12, "model")

# HRR (ANL, LEU) families, TECDOC-643 App. G-1 Table 3, and Lambda = 43.74 us
BETA_I = [2.7926e-4, 1.5178e-3, 1.3731e-3, 2.9627e-3, 9.4536e-4, 1.9716e-4]
LAM = [0.0127, 0.0317, 0.1167, 0.3121, 1.3985, 3.8521]
K = m.make_set("hrr", BETA_I, LAM, 43.74e-6)
B = K.beta


def test_beta_sum_and_mean_delay():
    assert B == pytest.approx(0.0072753, rel=1e-4)
    # mean delay = sum (b_i/b)/lam_i, by hand 12.625 s
    assert m.mean_delay(K) == pytest.approx(sum(b / l for b, l in zip(BETA_I, LAM)) / B)
    assert m.mean_delay(K) == pytest.approx(12.625, abs=1e-3)


def test_inhour_relation_is_satisfied_by_every_root():
    rho = 0.5 * B
    w = m.inhour_roots(rho, K)
    assert len(w) == 7
    assert w[0] > 0 and all(x < 0 for x in w[1:])
    for x in w:
        assert m.rho_of_omega(x, K) == pytest.approx(rho, rel=1e-9)
    # rho > 0: rho(w) < 0 on (-lam_1, 0), so the negative roots lie one
    # between each pair of consecutive poles -lam_i and one below -lam_6
    lam = sorted(LAM)
    for j, (a, b) in enumerate(zip(lam[:-1], lam[1:])):
        assert -b < w[j + 1] < -a
    assert w[6] < -lam[-1]


def test_roots_are_matrix_eigenvalues():
    rho = -0.5 * B
    assert np.allclose(np.sort(m.inhour_roots(rho, K)),
                       np.sort(m.eigen_info(rho, K)), rtol=1e-8)


def test_step_amplitudes_sum_to_one_and_match_matrix_exponential():
    rho = 0.5 * B
    w, A = m.step_residues(rho, K)
    assert A.sum() == pytest.approx(1.0, abs=1e-12)
    assert m.step_exact(rho, K, [10.0])[0] == pytest.approx(
        m.step_expm(rho, K, [10.0])[0], rel=1e-10)


def test_one_group_amplitudes_closed_form():
    lam, rho = 0.0792, 0.5 * B
    w1, w2, A1, A2 = m.one_group_amplitudes(rho, B, lam, 43.74e-6)
    # roots satisfy Lambda w^2 + (beta - rho + lam Lambda) w - lam rho = 0
    for x in (w1, w2):
        assert 43.74e-6 * x * x + (B - rho + lam * 43.74e-6) * x - lam * rho == \
            pytest.approx(0.0, abs=1e-12)
    assert A1 + A2 == pytest.approx(1.0)
    # same as the general residue route with one group
    k1 = m.make_set("1g", [B], [lam], 43.74e-6)
    assert m.step_exact(rho, k1, [2.0])[0] == pytest.approx(
        A1 * math.exp(2 * w1) + A2 * math.exp(2 * w2), rel=1e-10)
    # PJA limit: A1 -> beta/(beta - rho) = 2
    assert A1 == pytest.approx(2.0, rel=3e-3)


def test_prompt_jump_and_period_limits():
    assert m.prompt_jump_ratio(0.5 * B, B) == pytest.approx(2.0)
    assert m.prompt_jump_ratio(-10 * B, B) == pytest.approx(1 / 11)
    # small reactivity: T ~ (Lambda + sum b/l)/rho within a few per cent at 0.01 $
    T = m.stable_period(0.01 * B, K)
    assert T == pytest.approx(m.period_small_rho(0.01 * B, K), rel=0.04)
    # far above prompt critical: T ~ Lambda/(rho - beta)
    assert m.stable_period(2 * B, K) == pytest.approx(m.period_prompt(2 * B, K), rel=0.01)


def test_negative_period_tends_to_longest_precursor():
    T = -1.0 / m.inhour_roots(-100 * B, K)[0]
    assert T == pytest.approx(1 / 0.0127, rel=0.005)
    assert T > 1 / 0.0127


def test_pja_ramp_closed_form_solves_its_ode():
    a, lam = 0.1 * B, 0.0792
    t = np.array([2.0, 2.0 + 1e-5])
    n = m.pja_ramp_one_group(a, B, lam, t)
    dlogn = (math.log(n[1]) - math.log(n[0])) / 1e-5
    rho = a * 2.0
    assert dlogn == pytest.approx((lam * rho + a) / (B - rho), rel=1e-4)
    assert m.pja_ramp_one_group(a, B, lam, [0.0])[0] == pytest.approx(1.0)


def test_source_equilibrium_matches_source_multiplication():
    # rho = (k - 1)/k; n = Lambda S/(-rho); Lambda = l/k => n = l S k/(1 - k) / k ... = l S M
    k_, l_, S = 0.95, 1e-4, 1e6
    rho = (k_ - 1) / k_
    Lam = l_ / k_
    assert m.source_equilibrium(Lam * S, rho) == pytest.approx(l_ * S / (1 - k_))


def test_theta_methods_have_their_orders():
    rho = 0.5 * B
    exact = m.step_exact(rho, K, [1.0])[0]
    e = []
    for h in (0.01, 0.005):
        e.append(abs(m.theta_solve(m.step(rho), K, 1.0, h, 0.5).n[-1] / exact - 1))
    assert math.log(e[0] / e[1], 2) == pytest.approx(2.0, abs=0.05)
    assert m.explicit_limit(rho, K) == pytest.approx(2 / 84.063, rel=1e-3)


def test_book_dollar_set_sums_to_anl_beta_eff():
    """D-905: the scaled HRR set used by every program sums to 0.007275."""
    c = load(12, "common")
    k = c.hrr()
    assert k.beta == pytest.approx(0.007275, rel=1e-12)
    pub = c.hrr_published()
    assert pub.beta == pytest.approx(0.0072753, rel=1e-4)
    # relative shares and decay constants are unchanged by the scaling
    assert np.allclose(np.asarray(k.b) / k.beta, np.asarray(pub.b) / pub.beta)
    assert np.allclose(k.lam, pub.lam)


def _load_with_own_common(name):
    """Several chapters have a module named `common`; the shared loader only
    shadows model/inputs, so hide any cached `common` while Chapter 12's
    program imports its own."""
    import sys
    saved = sys.modules.pop("common", None)
    try:
        sys.modules["common"] = load(12, "common")
        return load(12, name)
    finally:
        sys.modules.pop("common", None)
        if saved is not None:
            sys.modules["common"] = saved


def test_prompt_age_matches_chapter_8():
    """The beta_eff estimate uses Ch 8's cell age (true mass ratios)."""
    lb = _load_with_own_common("l_beta_eff")
    r = lb.solve()
    assert r["tau_p"] == pytest.approx(39.64, abs=0.02)
    assert r["P_p"] == pytest.approx(0.7403, abs=2e-4)


def test_solver_reproduces_published_solutions():
    """Ganapol (2024), arXiv:2406.11822: other author, other method."""
    lb = _load_with_own_common("l_bench")
    for _, rows in lb.solve():
        for _, _, _, diff in rows:
            assert abs(diff) < 1e-11


def test_puzzle_of_the_chapter():
    """k = 1.001: prompt neutrons alone against the six-family model."""
    rho = 0.001 / 1.001
    assert rho / K.Lam == pytest.approx(22.84, abs=0.01)
    assert m.stable_period(rho, K) * math.log(2) == pytest.approx(42.6, abs=0.1)
    n = m.step_exact(rho, K, [0.1, 60.0])
    assert n[0] == pytest.approx(1.166, abs=1e-3)
    assert n[1] == pytest.approx(3.72, abs=0.01)


def test_cell_lifetime_uses_one_spectrum():
    """Speed and cross section from one Maxwellian spectrum (D-902): for a
    1/v absorber v Sigma_a is the 2200 m/s product, whatever the spectrum."""
    le = _load_with_own_common("lessons")
    d = le.lifetime()
    by_hand = 1.0 / (2.2e5 * 0.1776 * 2.0 / math.sqrt(math.pi))
    assert d["l_inf"] == pytest.approx(22.7e-6, abs=0.05e-6)
    assert d["l_inf"] == pytest.approx(by_hand, rel=1e-3)
    assert d["l_leak"] == pytest.approx(22.4e-6, abs=0.05e-6)
    assert d["Lam_cell"] == pytest.approx(13.9e-6, abs=0.05e-6)


def test_beta_eff_estimate_splits_into_three_factors():
    """Plutonium (+5 %) and library (-5 %) cancel; the importance ratio stays."""
    lf = _load_with_own_common("l_factors")
    s = lf.solve()
    f = [x for _, x in s["factors"]]
    assert f == pytest.approx([1.047, 0.951, 1.039], abs=1e-3)
    assert f[0] * f[1] * f[2] == pytest.approx(s["ratio"], rel=1e-9)
    assert s["b_burned_iv"] == pytest.approx(0.006603, abs=1e-6)


def test_measured_mean_delay_is_nearly_thirteen_seconds():
    lo = _load_with_own_common("l_onegroup")
    eff, delay, count = lo.precursor_count()
    assert delay == pytest.approx(8.98 / math.log(2), rel=1e-9)
    assert eff == pytest.approx(2100, abs=1)
    assert count == pytest.approx(1932, abs=2)


def test_shares_of_the_approach_to_equilibrium():
    """The seven terms carry the whole distance to the new equilibrium."""
    ls = _load_with_own_common("l_source")
    for d1, slowest in ((-0.5, 0.068), (-0.1, 0.639)):
        sh = ls.shares(-1.0, d1)
        assert sum(x for _, x in sh) == pytest.approx(1.0 - abs(d1), abs=1e-6)
        assert sh[0][1] == pytest.approx(slowest, abs=1e-3)


def test_explicit_step_with_frozen_precursors_by_hand():
    """1 -> 3.495 -> -0.235 at h = 30 ms: the three steps of the lesson."""
    a = 0.007275 / 43.74e-6
    n = [1.0]
    for _ in range(2):
        n.append(n[-1] + 0.030 * a * (1 - 0.5 * n[-1]))
    assert n[1] == pytest.approx(3.495, abs=1e-3)
    assert n[2] == pytest.approx(-0.235, abs=1e-3)
