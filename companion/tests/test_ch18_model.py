"""Chapter 18 model: hand-checked tests (pure functions only), and at the
end two checks that a lesson program and a figure agree with each other."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(18, "model")

LN2 = math.log(2.0)


def test_two_body_share_conserves_energy_and_momentum():
    q = 2312.3
    e1, e2 = m.two_body_share(q, 4.0026, 7.0160)
    assert e1 + e2 == pytest.approx(q, rel=1e-12)
    # equal and opposite momenta: m1 e1 = m2 e2
    assert 4.0026 * e1 == pytest.approx(7.0160 * e2, rel=1e-12)
    assert e1 == pytest.approx(1472.3, abs=0.1)


def test_q_value_is_difference_of_mass_excesses():
    assert m.q_value([1.0, 2.0], [0.5, 0.25]) == pytest.approx(2.25)


def test_coax_field_and_induced_fraction():
    a, b, v = 0.0025, 1.27, 1200.0
    assert m.coax_field(v, a, b, a) == pytest.approx(v / (a * math.log(b / a)))
    # whole gap from cathode to wire induces the full charge
    assert m.induced_fraction_coax(b, a, a, b) == pytest.approx(1.0, rel=1e-12)


def test_tube_efficiency_thin_limit_and_one_over_v():
    n, s0, ell = 1.0e18, 3840.0, 0.01
    thin = n * s0 * 1e-24 * ell
    assert m.tube_efficiency(n, s0, ell) == pytest.approx(thin, rel=1e-3)
    # at 4 E0 the cross section is halved (1/v)
    assert m.tube_efficiency(n, s0, ell, e_ev=4 * 0.0253) == pytest.approx(thin / 2, rel=1e-3)


def test_campbell_moments_rectangular_pulses():
    mean, var = m.campbell_moments(1.0e6, 30e-15, 1.0e-7)
    assert mean == pytest.approx(3.0e-8, rel=1e-12)
    assert var == pytest.approx(1.0e6 * (30e-15) ** 2 / 1.0e-7, rel=1e-12)


def test_spnd_step_limits_without_isomer():
    lam1 = LN2 / 42.3
    rh = m.Rhodium(lam1, LN2 / (4.34 * 60), 0.0, 0.9987, 0.07)
    assert float(m.spnd_step(np.array([0.0]), rh)[0]) == pytest.approx(0.07, abs=1e-12)
    assert float(m.spnd_step(np.array([1.0e5]), rh)[0]) == pytest.approx(1.0, abs=1e-9)
    t90 = m.time_to_fraction(m.spnd_step, 0.90, rh)
    assert t90 == pytest.approx(math.log(0.93 / 0.10) / lam1, rel=1e-6)


def test_net_rate_and_optimal_split():
    r, u = m.net_rate(2500, 100.0, 500, 100.0)
    assert r == pytest.approx(20.0)
    assert u == pytest.approx(math.sqrt(25 / 100 + 5 / 100), rel=1e-12)
    assert m.optimal_split(25.0, 5.0) == pytest.approx(math.sqrt(5.0))


def test_two_source_exact_on_model_data():
    tau = 4.0e-6
    n1, n2 = 4.0e4, 6.0e4
    m1, m2, m12 = (m.nonpar_obs(x, tau) for x in (n1, n2, n1 + n2))
    assert m.two_source_tau(m1, m2, m12) == pytest.approx(tau, rel=1e-9)


def test_foil_factors_and_inverse():
    lam = LN2 / 3600.0
    fs, fd, fc = m.factors(lam, 3600.0, 3600.0, 1.0e-6)
    assert fs == pytest.approx(0.5)
    assert fd == pytest.approx(0.5)
    assert fc == pytest.approx(1.0, abs=1e-6)
    c = m.counts_from_rate(1.0e-8, 1.0e16, lam, 600.0, 100.0, 300.0, 0.01, 0.9)
    r = m.rate_from_counts(c, 1.0e16, lam, 600.0, 100.0, 300.0, 0.01, 0.9)
    assert r == pytest.approx(1.0e-8, rel=1e-12)


def test_best_half_life_is_the_maximum():
    a, b = 600.0, 7200.0
    lam_star = math.log(1 + a / b) / a

    def g(x):
        return (1 - math.exp(-x * a)) * math.exp(-x * b)

    assert g(lam_star) > g(lam_star * 1.01)
    assert g(lam_star) > g(lam_star * 0.99)
    # equal times: optimum half-life equals the irradiation time, maximum 1/4
    lam_eq = math.log(2.0) / 3600.0
    assert (1 - math.exp(-lam_eq * 3600)) * math.exp(-lam_eq * 3600) == pytest.approx(0.25)


def test_westcott_ratio_and_inverse_agree():
    w = m.westcott_w(0.0253, 0.5)
    assert w == pytest.approx(4 / math.sqrt(math.pi) * math.sqrt(0.0253 / 0.5))
    s0 = m.s0_value(1550.0, 98.65, 0.0253, 0.5)
    rcd = m.rcd_westcott(1.005, s0, 0.15, w)
    assert m.index_from_rcd(rcd, 1.005, s0, w) == pytest.approx(0.15, rel=1e-12)


def test_wls_with_prior_scalar_is_weighted_mean():
    a = np.array([[2.0]])
    r = np.array([10.0])
    v_r = np.array([[1.0]])
    phi0 = np.array([4.0])
    v0 = np.array([[4.0]])
    post, vp = m.unfold_wls(a, r, v_r, phi0, v0)
    w_data, w_prior = a[0, 0] ** 2 / v_r[0, 0], 1 / v0[0, 0]
    expect = (w_data * r[0] / a[0, 0] + w_prior * phi0[0]) / (w_data + w_prior)
    assert post[0] == pytest.approx(expect, rel=1e-12)
    assert vp[0, 0] == pytest.approx(1 / (w_data + w_prior), rel=1e-12)


def test_cosine_fit_recovers_noiseless_shape():
    z = np.linspace(-27.0, 27.0, 10)
    y = 0.9 * np.cos(math.pi * (z - 1.5) / 76.0)
    phi0, z0, h, rms = m.cosine_fit(z, y, np.arange(70.0, 82.0, 0.05))
    assert z0 == pytest.approx(1.5, abs=0.01)
    assert h == pytest.approx(76.0, abs=0.05)
    assert phi0 == pytest.approx(0.9, rel=1e-3)
    assert m.chopped_cosine_ratio(60.0, 76.0) == pytest.approx(0.7627, abs=1e-4)


def test_calorimeter_solution_and_fit():
    q, cp, h = 1.5, 0.892, 0.010
    t = np.arange(0.0, 601.0, 10.0)
    th = m.calorimeter_temperature(t, q, cp, h)
    slope0 = (m.calorimeter_temperature(np.array([1e-4]), q, cp, h)[0]) / 1e-4
    assert slope0 == pytest.approx(q / cp, rel=1e-4)
    assert th[-1] == pytest.approx(q / h * (1 - math.exp(-600 * h / cp)), rel=1e-12)
    t_inf, tau, _ = m.fit_exponential_rise(t, th, np.arange(80.0, 100.0, 0.01))
    assert tau == pytest.approx(cp / h, abs=0.01)
    assert t_inf == pytest.approx(q / h, rel=1e-3)


def test_gamma_thermometer_formulas():
    assert m.gamma_thermometer_dt(1.5, 2.699, 0.4, 1.8) == pytest.approx(1.5 * 2.699 * 0.16 / 7.2)
    assert m.gamma_thermometer_axial_dt(1.5, 2.699, 4.0, 1.8) == pytest.approx(
        1.5 * 2.699 * 16 / 14.4)


def test_uncertainty_rules():
    assert m.product_rel_unc([0.03, 0.04]) == pytest.approx(0.05)
    assert m.ratio_rel_unc(0.02, 0.02, 1.0) == pytest.approx(0.0, abs=1e-12)
    assert m.rect_std(math.sqrt(3.0)) == pytest.approx(1.0)


def test_ranges_figure_draws_the_programs_windows():
    """diagrams/ch18-ranges.tex carries the window ends typed in as log10
    values; they must be the ones we8_ranges computes (round 2 moved the
    Campbell and ion-chamber lower ends by more than a decade)."""
    import os
    import re

    from homayoun.report import ROOT
    w8 = load(18, "we8_ranges")
    tex = open(os.path.join(ROOT, "diagrams", "ch18-ranges.tex"), encoding="utf-8").read()
    bars = re.findall(r"\(axis cs:(-?[\d.]+),(\d)\) -- \(axis cs:(-?[\d.]+),\d\)", tex)
    drawn = {int(y): (float(a), float(b)) for a, y, b in bars}
    for row, (_, lo, hi) in zip((4, 3, 2, 1, 0), w8.windows()):
        assert drawn[row][0] == pytest.approx(math.log10(lo), abs=2e-3)
        assert drawn[row][1] == pytest.approx(math.log10(hi), abs=2e-3)


def test_shielded_cobalt_wire_scales_with_its_self_shielding():
    lt = load(18, "l_trap")
    shielded, alloy = lt.wire_depressions()
    # Chapter 26's G_th of a 1 mm cobalt wire is 0.815; the bare-wire
    # depression is -0.752 % (l_trap's table), so about 0.815 x -0.752
    assert shielded == pytest.approx(-0.752 * 0.8149, rel=5e-3)
    assert -0.006 < alloy < 0
