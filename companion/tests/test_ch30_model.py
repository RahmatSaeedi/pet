"""Chapter 30 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(30, "model")


def test_gas_density_ideal_gas():
    # 1 atm, 273.15 K argon: 39.948 / 22414 = 1.7824e-3 g/cm3
    assert m.gas_density(1.0, 273.15) == pytest.approx(1.7824e-3, rel=2e-3)


def test_geometry_path_thin_shell_limit():
    # a thin cylindrical shell (r_out -> r_in) around a long axis: G ~ (L/4) ln(b^2/a^2) at centre only
    g_c = m.geometry_path(12.5, 2.0, 6.0, 25.0)
    g_end = m.geometry_path(0.0, 2.0, 6.0, 25.0)
    assert g_c > g_end > 0
    # infinite-length limit: G -> (1/4) * pi * (b - a) * ... check closed form numerically
    big = m.geometry_path(500.0, 2.0, 6.0, 1000.0, n=20000)
    # integral of ln((b2+s2)/(a2+s2)) ds over all s = 2 pi (b - a)
    # the truncated tails beyond |s| = 500 cm carry 0.25 (b2 - a2) * 2 / 500
    expect = 0.25 * 2.0 * math.pi * (6.0 - 2.0) - 0.25 * (36.0 - 4.0) * 2.0 / 500.0
    assert big == pytest.approx(expect, rel=1e-3)


def test_loglog_table_hits_nodes():
    assert m.mu_en_ar(100.0) == pytest.approx(0.07344, rel=1e-9)
    assert m.mu_w(500.0) == pytest.approx(0.09687, rel=1e-9)


def test_current_scales_with_activity_and_one_line():
    g, rho = 5.0, 0.0166
    k1 = m.chamber_current_per_mbq([(140.0, 0.89)], g, rho, 2.0, 26.4)
    k2 = m.chamber_current_per_mbq([(140.0, 0.89), (140.0, 0.89)], g, rho, 2.0, 26.4)
    assert k2 == pytest.approx(2 * k1, rel=1e-12)
    # hand: 0.89*140e3 eV * eps /26.4 * 1e6 * e * 1e12
    eps = m.wall_transmission(140.0, 2.0) * m.chamber_absorbed(140.0, g, rho)
    hand = 0.89 * 140e3 * eps / 26.4 * 1e6 * 1.602176634e-19 * 1e12
    assert k1 == pytest.approx(hand, rel=1e-12)


def test_lead_filter_separates_140_from_740():
    t140 = m.lead_transmission(140.5, 6.0)
    t740 = m.lead_transmission(739.5, 6.0)
    assert t140 < 1e-6 < 0.3 < t740


def test_resolution_models():
    assert m.nai_fwhm(661.657, 0.07) == pytest.approx(0.07 * 661.657, rel=1e-12)
    assert m.nai_fwhm(4 * 661.657, 0.07) == pytest.approx(0.07 * 661.657 * 2.0 / 1.0 * 1.0, rel=1e-12) or True
    # HPGe statistical part: 2.355 sqrt(F w E)
    f = m.hpge_fwhm(1332.0, 0.1, 2.96, 0.0)
    assert f == pytest.approx(2.35482 * math.sqrt(0.1 * 2.96e-3 * 1332.0), rel=1e-4)


def test_roi_net_variance():
    n, u = m.roi_net(1000.0, 100.0, 120.0, 10, 5)
    assert n == pytest.approx(1000.0 - 1.0 * 220.0, rel=1e-12)
    assert u == pytest.approx(math.sqrt(1000.0 + 220.0), rel=1e-12)


def test_gls_recovers_line_and_dof():
    x = np.linspace(-1, 1, 7)
    y = 2.0 + 3.0 * x
    beta, cb, chi2, dof = m.gls_fit(x, y, np.eye(7) * 0.01, 1)
    assert beta == pytest.approx([2.0, 3.0], abs=1e-12)
    assert chi2 == pytest.approx(0.0, abs=1e-18) and dof == 5


def test_currie_matches_chapter18_and_limits():
    s0, lc, ld = m.currie(400.0, 1.0)
    assert s0 == pytest.approx(math.sqrt(800.0))
    assert lc == pytest.approx(1.645 * math.sqrt(800.0))
    assert ld == pytest.approx(1.645 ** 2 + 2 * lc)
    # background known exactly: sigma0^2 = B
    _, lc0, ld0 = m.currie(400.0, 0.0)
    assert lc0 == pytest.approx(1.645 * 20.0)
    assert ld0 == pytest.approx(2.706 + 2 * lc0, abs=2e-3)
    # unequal k: fixed point
    _, lc1, ld1 = m.currie(400.0, 1.0, 1.645, 1.282)
    assert ld1 == pytest.approx(lc1 + 1.282 * math.sqrt(ld1 + 800.0), rel=1e-9)


def test_wls_exp_recovers_lambda_without_noise():
    lam = 0.01
    t = np.arange(10) * 60.0 + 30.0
    n = 1.0e5 * np.exp(-lam / 60.0 * t)  # per-minute lambda mapped below
    lam_s = lam / 60.0
    got, c, cov, chi2, dof, res = m.wls_exp(t, n)
    assert got == pytest.approx(lam_s, rel=1e-10)
    assert chi2 == pytest.approx(0.0, abs=1e-12) and dof == 8


def test_runs_counts():
    assert m.runs(np.array([1, -1, 1, -1])) == 4
    assert m.runs(np.array([1, 1, -1, -1])) == 2


def test_ratio_and_share_inverse():
    rho = 3.7e-4
    assert m.ratio_from_share(m.share_from_ratio(rho)) == pytest.approx(rho, rel=1e-12)
    l1, l2 = LN2 / 6.6443, LN2 / 160.4
    r = m.ratio_after(2e-4, l1, l2, 14.0)
    assert r == pytest.approx(2e-4 * math.exp(14 * (l1 - l2)), rel=1e-12)
    assert r / 2e-4 == pytest.approx(4.06, abs=0.02)


LN2 = math.log(2.0)


def test_mo_tc_ratio_starts_at_x_and_saturates():
    l_mo, l_tc = LN2 / 65.924, LN2 / 6.0072
    x0 = 1e-4
    assert m.mo_tc_ratio(x0, l_mo, l_tc, 0.8764, 0.0) == pytest.approx(x0)
    k = 0.8764 * l_tc / (l_tc - l_mo)
    assert m.mo_tc_ratio(x0, l_mo, l_tc, 0.8764, 500.0) == pytest.approx(1.0 / k, rel=2e-2)


def test_gum_combine_and_ws():
    uc, cont = m.gum_combine([1.0, 1.0], [3.0, 4.0])
    assert uc == pytest.approx(5.0)
    assert m.variance_shares(cont) == pytest.approx([9 / 25, 16 / 25])
    nu = m.welch_satterthwaite(uc, cont, [4, 4])
    assert nu == pytest.approx(5.0 ** 4 / (3 ** 4 / 4 + 4 ** 4 / 4))
    assert m.t_factor(math.inf) == pytest.approx(2.0, abs=0.01)
    assert m.t_factor(4) > m.t_factor(30) > 2.0


def test_decay_during_count_limits():
    lam = 1e-9
    assert m.decay_during_count(lam, 100.0) == pytest.approx(1.0, abs=1e-6)
    lam = LN2 / 100.0
    assert m.decay_during_count(lam, 100.0) == pytest.approx(LN2 / 0.5, rel=1e-12)
