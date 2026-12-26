"""Chapter 2 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(2, "model")


def test_decays_in_window_limits():
    # whole decay of 1 Bq with T1/2 = ln2 s (lambda = 1/s): 1 decay-second
    assert m.decays_in_window(1.0, math.log(2), 0.0, 1e6) == pytest.approx(1.0)
    # short window: about a0 * t_len
    assert m.decays_in_window(5.0, 1e9, 0.0, 2.0) == pytest.approx(10.0, rel=1e-6)
    # one half-life of delay halves the decays in the same window
    a = m.decays_in_window(1.0, 100.0, 0.0, 10.0)
    b = m.decays_in_window(1.0, 100.0, 100.0, 10.0)
    assert b == pytest.approx(a / 2)


def test_axial_acceptance_by_hand():
    # centre of a scanner whose AFOV equals its diameter: h = R -> 1/sqrt2
    assert m.axial_acceptance(0.0, 80.0, 80.0) == pytest.approx(1 / math.sqrt(2))
    # outside the FOV nothing is accepted
    assert m.axial_acceptance(50.0, 80.0, 80.0) == 0.0
    # long scanner tends to 1 at the centre
    assert m.axial_acceptance(0.0, 1e6, 80.0) == pytest.approx(1.0, abs=1e-6)


def test_sensitivity_and_efficiency_round_trip():
    s = m.sensitivity_cps_per_kBq(0.9673, 0.6, 0.05)
    # 1000 * 0.9673 * 0.36 * 0.05 = 17.41
    assert s == pytest.approx(17.4114)
    assert m.detection_efficiency(s, 0.9673, 0.05) == pytest.approx(0.6)


def test_randoms_formulas():
    # 2tau = 5 ns, 100 kcps each: 5e-9 * 1e5 * 1e5 = 50 cps
    assert m.randoms_pair(5e-9, 1e5, 1e5) == pytest.approx(50.0)
    # N detectors, s = S/N each, f_c N^2/2 pairs: R = 2tau s^2 f_c N^2/2
    n, big_s, f = 100, 1e6, 0.4
    by_pairs = 5e-9 * (big_s / n) ** 2 * f * n * n / 2
    assert m.randoms_scanner(5e-9, f, big_s) == pytest.approx(by_pairs)


def test_dead_time_models_agree_at_low_rate():
    assert m.paralyzable(1e3, 1e-8) == pytest.approx(1e3, rel=1e-4)
    assert m.nonparalyzable(1e3, 1e-8) == pytest.approx(1e3, rel=1e-4)
    # paralyzable maximum at n = 1/tau equals 1/(e tau)
    assert m.paralyzable(1e8, 1e-8) == pytest.approx(1e8 / math.e)


def test_necr_by_hand():
    # T = 100, S = 50, R = 50: k=1 -> 10000/200 = 50 ; k=2 -> 10000/250 = 40
    assert m.necr(100.0, 50.0, 50.0, 1.0) == pytest.approx(50.0)
    assert m.necr(100.0, 50.0, 50.0, 2.0) == pytest.approx(40.0)
    # no scatter, no randoms: NECR = T
    assert m.necr(7.0, 0.0, 0.0) == pytest.approx(7.0)


def test_necr_peak_closed_form_matches_grid():
    sc = m.Scanner(3e4, 0.35, 1e6, 0.3, 4e-9, 1e-8)
    for k in (0.0, 1.0, 2.0):
        a = np.linspace(0.01, 200.0, 200001)
        t, s, r, _, _ = m.count_rates(a, sc)
        grid = a[int(np.argmax(m.necr(t, s, r, k)))]
        assert m.necr_peak(sc, k) == pytest.approx(grid, abs=2e-3)
    # without randoms the peak is at 1/gamma = 1 / (2 tau_d singles)
    assert m.necr_peak(sc, 0.0) == pytest.approx(1 / (2 * 1e-8 * 1e6))


def test_tof_dx_and_gain():
    # 1 ns -> c * 1e-9 / 2 = 149.9 mm
    assert m.tof_dx_mm(1000.0) == pytest.approx(149.896229, rel=1e-9)
    assert m.tof_gain(300.0, 30.0) == pytest.approx(10.0)
    assert m.tof_gain(300.0, 30.0, 1.6) == pytest.approx(6.25)


def test_gaussian_effective_length():
    # 2 sqrt(pi) / (2 sqrt(2 ln2)) = 3.544908 / 2.354820 = 1.505384
    assert m.gaussian_effective_length(1.0) == pytest.approx(1.505384, rel=1e-6)
    x = np.linspace(-50, 50, 200001)
    box = np.where(np.abs(x) <= 10, 1.0, 0.0)
    assert m.kernel_effective_length(x, box) == pytest.approx(20.0, rel=1e-3)


def test_resolution_budget_by_hand():
    b = m.resolution_budget(4.0, 0.0, 1000.0, 0.0, 1.0, 0.0022)
    # sqrt(2^2 + 2.2^2) = 2.9732
    assert b["total"] == pytest.approx(math.hypot(2.0, 2.2))
    b2 = m.resolution_budget(4.0, 0.0, 1000.0, 0.0, 1.25, 0.0022)
    assert b2["total"] == pytest.approx(1.25 * math.hypot(2.0, 2.2))


def test_rc_sphere_limits():
    assert m.rc_sphere_centre(100.0, 1.0) == pytest.approx(1.0)
    assert m.rc_sphere_centre(0.01, 10.0) == pytest.approx(0.0, abs=1e-6)
    # u = R/sigma = 1: erf(1/sqrt2) - sqrt(2/pi) e^-0.5 = 0.68269 - 0.48394
    sigma = 2.0
    rc = m.rc_sphere_centre(2 * sigma, sigma * m.FWHM_PER_SIGMA)
    assert rc == pytest.approx(0.198748, rel=1e-5)
    # the sphere mean is below the centre value
    assert m.rc_sphere_mean(10.0, 4.0, n=50000) < m.rc_sphere_centre(10.0, 4.0)


def test_suv_dose_and_supply_helpers():
    # 5 kBq/mL, 350 MBq, 70 kg: 5 / (350e3/70e3) = 1.0
    assert m.suv(5.0, 350.0, 70.0) == pytest.approx(1.0)
    assert m.quadrature(0.03, 0.04) == pytest.approx(0.05)
    assert m.effective_dose(0.019, 200.0) == pytest.approx(3.8)
    # ten times the sensitivity at half the activity: t / 5
    assert m.iso_count_time(20.0, 1.0, 250.0, 10.0, 125.0) == pytest.approx(4.0)
    assert m.capacity_per_scanner(8, 0.85, 45) == 9
    assert m.operating_concentration(100.0, 0.0, 110.0, 50.0) == pytest.approx(2.0)


def test_weighted_scores():
    n = m.normalize({"a": 1.0, "b": 3.0}, higher_is_better=False)
    assert n == {"a": 1.0, "b": 0.0}
    tot = m.weighted_scores({"a": {"x": 1.0, "y": 0.0}, "b": {"x": 0.0, "y": 1.0}},
                            {"x": 0.7, "y": 0.3})
    assert tot["a"] == pytest.approx(0.7)


# ---------------------------------------------------------------- v4 additions


def test_acollinearity_and_compton_by_hand():
    # blur k D = R delta / 2 = D delta / 4 -> delta = 4 k
    assert m.acollinearity_angle(0.0022) == pytest.approx(0.0088)
    # 511 keV back-scattered: 511 / (1 + 2) = 170.33 keV
    assert m.compton_energy(511.0, math.pi, 511.0) == pytest.approx(511.0 / 3)
    # 90 degrees: 511 / 2
    assert m.compton_energy(511.0, math.pi / 2, 511.0) == pytest.approx(255.5)
    th = m.compton_angle(511.0, 400.0, 511.0)
    assert m.compton_energy(511.0, th, 511.0) == pytest.approx(400.0)


def test_mixture_and_interpolation():
    # log-log through (1,1) and (2,4) is y = x^2
    assert m.loglog(1.5, 1.0, 2.0, 1.0, 4.0) == pytest.approx(2.25)
    w = m.mass_fractions({"H": 2, "O": 1}, {"H": 1.0, "O": 16.0})
    assert w["O"] == pytest.approx(16 / 18)
    assert m.mixture_mu_rho({"a": 0.25, "b": 0.75}, {"a": 4.0, "b": 0.0}) == 1.0
    assert m.interaction_probability(1.0, 0.0) == 0.0


def test_gauss_fraction():
    # +-1 sigma holds 68.27 %; FWHM = 2.3548 sigma
    f = m.gauss_fraction(-1.0, 1.0, 0.0, m.FWHM_PER_SIGMA)
    assert f == pytest.approx(0.682689, rel=1e-5)
    # +- FWHM/2 holds 76.10 %
    assert m.gauss_fraction(-0.5, 0.5, 0.0, 1.0) == pytest.approx(0.761, abs=1e-3)


def test_line_source_closed_form_matches_numeric():
    for L in (26.1, 106.0, 194.0):
        assert m.line_source_mean_closed(70.0, L, 88.6) == pytest.approx(
            m.line_source_acceptance(70.0, L, 88.6), rel=1e-4)


def test_pair_response_and_survival():
    assert m.pair_response(0.0, 4.0) == pytest.approx(1.0)
    assert m.pair_response(1.0, 4.0) == pytest.approx(0.5)   # FWHM = d/2
    assert m.pair_response(2.5, 4.0) == 0.0
    assert m.pair_survival(0.1, 30.0) == pytest.approx(math.exp(-3.0))


def test_budget_factor_parts_multiply():
    tot, pf, tf = m.budget_factor(0.9673, 2.0, 0.1749, 3.0)
    assert pf == pytest.approx(0.9673 / 0.1749)
    assert tf == pytest.approx(2.0 / 3.0)
    assert tot == pytest.approx(pf * tf)
    # W for a long-lived nuclide tends to the acquisition time
    assert m.window_weight(1e12, 0.0, 600.0) == pytest.approx(600.0, rel=1e-6)


def test_fit_line_and_dose_helpers():
    a, b = m.fit_line([0, 1, 2, 3], [1, 3, 5, 7])
    assert (a, b) == (pytest.approx(1.0), pytest.approx(2.0))
    # 1 Bq of a nuclide with T1/2 = ln2 s gives 1 decay in total
    assert m.cumulated_decays(1.0, math.log(2)) == pytest.approx(1.0)
    # 1e13 decays x 1 MeV in 1 kg = 1.602 J/kg = 1602 mGy
    assert m.mean_absorbed_dose_mGy(1e13, 1.0, 1.0) == pytest.approx(1602.18, rel=1e-5)


def test_slab_recovery_centre_and_mean():
    # centre: erf(w/(2 sqrt2 sigma)); w = FWHM -> erf(0.8326) = 0.7610
    assert m.rc_slab_centre(1.0, 1.0) == pytest.approx(0.76100, abs=1e-4)
    # mean equals the numerical average of the blurred slab profile
    x = np.linspace(-5.0, 5.0, 20001)
    sig = 4.0 / m.FWHM_PER_SIGMA
    prof = [0.5 * (math.erf((5 + xx) / (math.sqrt(2) * sig))
                   + math.erf((5 - xx) / (math.sqrt(2) * sig))) for xx in x]
    assert m.rc_slab_mean(10.0, 4.0) == pytest.approx(float(np.mean(prof)), rel=1e-4)
    assert m.rc_slab_mean(10.0, 4.0) < m.rc_slab_centre(10.0, 4.0)


def test_simulated_slice_projects_and_comes_back():
    im = load(2, "imaging")
    # a disc of radius 50 mm: the longest chord is 100 mm, a miss gives 0
    p = im.project([(0, 0, 50.0, 50.0, 1.0)])
    assert p.max() == pytest.approx(100.0, rel=1e-3)
    assert p[:, 0].max() == 0.0
    # filtered back-projection returns the value that was put in
    img = im.fbp(p)
    assert im.disc(img, 0, 0, 30)[0] == pytest.approx(1.0, abs=0.02)
    assert im.disc(img, 90, 90, 20)[0] == pytest.approx(0.0, abs=0.02)


def test_repeated_dead_time_correction_finds_the_low_root():
    dt = load(2, "deadtime")
    steps = dt.correct(20.0, 0.014, 60)          # Mcps, us
    low, high = dt.two_roots(20.0, 0.014)
    assert steps[-1] == pytest.approx(low, rel=1e-6)
    assert low * math.exp(-low * 0.014) == pytest.approx(20.0, rel=1e-6)
    assert high > 4 * low                        # the repetition never finds it


def test_constant_calibrator_error_cancels_in_one_suv():
    w7 = load(2, "we7_suv")
    # the same 5 % error in the calibration phantom and in the syringe
    c, a, mass = 12.0, 171.2e3, 75e3
    assert (1.05 * c) / (1.05 * a / mass) == pytest.approx(c / (a / mass))
    comp, e_dc, f_res = w7.solve()
    ours, theirs, same, both = w7.totals(comp["F-18"], e_dc)
    assert 100 * ours == pytest.approx(
        math.sqrt(25 + 9 + (100 / 75) ** 2 + 1.894 ** 2), rel=1e-3)
    assert theirs ** 2 - ours ** 2 == pytest.approx(e_dc ** 2)
    assert both ** 2 - 2 * ours ** 2 == pytest.approx(e_dc ** 2)
    assert same < ours < theirs < both


def test_long_scanner_policies_by_hand():
    w4 = load(2, "we4_lafov")
    g_counts, g_snr = w4.patient_gain()
    assert g_counts == pytest.approx(16.06 / 1.63)
    assert g_snr < g_counts
    _, share, rows = w4.solve()
    by = {r[0][:2]: r for r in rows}
    assert by["S3"][3] == pytest.approx(20 / g_counts * 2)      # minutes
    assert by["S4"][3] == pytest.approx(2 * by["S3"][3])
    assert [by[k][5] for k in ("S0", "S1", "S3", "S4", "M2")] == [18, 30, 28, 24, 12]
    # half the syringe, same times of day: exactly half the production
    assert by["M1"][8] == pytest.approx(0.5 * by["S0"][8])
    # half the syringe over 40 min: below half, because patients are lost
    assert by["M2"][7] < by["M1"][7] and by["M2"][8] < by["M1"][8]


def test_half_syringe_minutes_rule_decay_and_randoms():
    w4 = load(2, "we4_lafov")
    rule, decay, necr, full, kept = w4.half_dose_minutes()
    lam = math.log(2) / 109.77
    assert rule == 40.0
    assert 1 - math.exp(-lam * decay) == pytest.approx(2 * (1 - math.exp(-lam * 20)),
                                                       rel=1e-3)
    assert rule < necr < decay                   # fewer randoms win part of it back
    assert full == pytest.approx(52e6, rel=0.02) and 0.96 < kept < 0.99


def test_second_hand_scanner_peak_and_relative_jitter():
    sc, rows, pk, a_grid, _ = load(2, "we2_necr").second_hand()
    assert pk == pytest.approx(a_grid, abs=0.01)
    # a = 10: trues 30 x 10 x exp(-0.48)
    assert rows[2][1] == pytest.approx(300 * math.exp(-0.48), rel=1e-6)
    # light yield 3.29 times lower and 7.5 times slower: sqrt(24.7) = 5.0
    assert math.sqrt(27.0 / 8.2 * 300 / 40) == pytest.approx(4.97, abs=0.01)


def test_shrinking_lesion_reads_paler():
    rows = {r[0]: r for r in load(2, "we8_rc").shrinking()}
    for n, rc14, rc7, s14, s7, change in rows.values():
        assert s7 == pytest.approx(1 + 4 * rc7)
        assert change < 0
    assert rows["F-18"][5] > rows["Ga-68"][5] > rows["Rb-82"][5]


def test_long_ring_gain_is_largest_for_the_whole_body():
    gain = load(2, "gain")
    rng = np.random.default_rng(1)
    n = 200_000
    short = {p: gain.pairs_seen(gain.SHORT, p, 1e9, rng, n) for p in (gain.SHORT, 2.0)}
    whole = (gain.pairs_seen(gain.LONG, gain.LONG, 1e9, rng, n)
             / (short[gain.SHORT] * gain.SHORT / gain.LONG))
    region = gain.pairs_seen(gain.LONG, gain.SHORT, 1e9, rng, n) / short[gain.SHORT]
    middle = gain.pairs_seen(gain.LONG, 2.0, 1e9, rng, n) / short[2.0]
    assert whole > 2 * region > 2 * middle > 2
