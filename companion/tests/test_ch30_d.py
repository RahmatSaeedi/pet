"""Chapter 30 spectrometry lessons: hand-checked values of lib_d."""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from homayoun.chapters import load  # noqa: E402
d = load(30, "lib_d")
m = load(30, "model")


def test_compton_edge_hand_values():
    # E^2 / (E + 255.5) : 661.657 -> 477.3 ; 208.366 -> 93.6 ; 140.511 -> 49.86
    assert d.compton_edge(661.657) == pytest.approx(477.33, abs=0.02)
    assert d.compton_edge(208.3662) == pytest.approx(93.60, abs=0.02)
    assert d.compton_edge(140.511) == pytest.approx(49.86, abs=0.02)
    assert d.backscatter_energy(661.657) == pytest.approx(184.32, abs=0.02)


def test_edge_plus_backscatter_is_energy():
    for e in (100.0, 662.0, 2000.0):
        assert d.compton_edge(e) + d.backscatter_energy(e) == pytest.approx(e)


def test_escape_peaks():
    se, de = d.escape_peaks(1274.537)
    assert se == pytest.approx(763.5, abs=0.1)
    assert de == pytest.approx(252.5, abs=0.1)


def test_klein_nishina_integral_matches_closed_form():
    t = np.arange(0.05, 700.0, 0.1)
    area = float(np.sum(d.kn_dsigma_dt(t, 661.657)) * 0.1)
    assert area == pytest.approx(d.kn_total(661.657), rel=5e-4)


def test_kn_total_low_energy_limit_is_thomson():
    thomson = 8.0 * math.pi / 3.0 * d.R_E ** 2
    assert d.kn_total(1.0) == pytest.approx(thomson, rel=1e-2)


def test_fano_width_hand_value():
    # 2.3548 sqrt(0.10 * 2.96e-3 * 661.657) = 1.042 keV
    assert d.fano_fwhm_kev(661.657, 0.10, 2.96) == pytest.approx(1.0421, abs=1e-3)
    assert d.carriers(661.657, 2.96) == pytest.approx(223533.0, abs=1.0)


def test_nai_photoelectrons():
    assert d.nai_photoelectrons(0.07) == pytest.approx(1132.0, abs=1.0)


def test_doublet_valley_behaviour():
    # far apart: deep dip; at one FWHM a weak dip (0.94); below it none
    assert d.doublet_valley(10.0, 1.0) < 0.001
    assert 0.93 < d.doublet_valley(1.0, 1.0) < 0.95
    assert d.doublet_valley(0.5, 1.0) > 1.0


def test_smear_conserves_area():
    chan = np.arange(0.5, 400.5, 1.0)
    out = d.smear(np.array([200.0]), np.array([1000.0]), chan, lambda e: 2.0)
    assert out.sum() == pytest.approx(1000.0, rel=1e-6)


def test_roi_hand_example():
    # G = 10540, B1 = 1310, B2 = 1150, n = 7, m = 5: N = 8818, u = 108.38
    n, u = m.roi_net(10540.0, 1310.0, 1150.0, 7, 5)
    assert n == pytest.approx(8818.0)
    assert u == pytest.approx(108.38, abs=0.01)


def test_roi_from_counts_flat_background_unbiased():
    counts = np.full(60, 100.0)
    counts[28:33] += 1000.0
    g, b1, b2, net, u = d.roi_from_counts(counts, 28, 5, 5)
    assert net == pytest.approx(5000.0 - 0.0)
    assert (b1, b2) == (500.0, 500.0)


def test_roi_variance_matches_monte_carlo():
    rng = np.random.default_rng(1)
    nets, us = [], []
    base = np.full(40, 80.0)
    for _ in range(3000):
        c = rng.poisson(base).astype(float)
        c[18:23] += rng.poisson(2000.0, 5)
        r = d.roi_from_counts(c, 18, 5, 5)
        nets.append(r[3])
        us.append(r[4])
    assert np.std(nets, ddof=1) == pytest.approx(np.mean(us), rel=0.05)


def test_sum_loss_factor_hand_value():
    # eps_t = 0.0116, p = 0.9998 -> C = 0.9884
    assert m.sum_loss_factor(0.0116, 0.9998) == pytest.approx(0.9884, abs=1e-4)


def test_decay_during_count_series():
    lam = math.log(2) / 6586.2
    x = lam * 1800.0
    assert m.decay_during_count(lam, 1800.0) == pytest.approx(1 + x / 2 + x * x / 12, abs=1e-5)
    assert m.decay_during_count(lam, 1800.0) == pytest.approx(1.0977, abs=1e-4)


def test_two_gauss_model_area():
    x = np.arange(380.5, 420.5, 1.0)
    y = d.two_gauss_model(x, 0.0, 0.0, 1000.0, 500.0, 400.0, 405.0, 1.5)
    assert y.sum() == pytest.approx(1500.0, rel=1e-4)
