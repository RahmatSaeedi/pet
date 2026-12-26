"""Chapter 7, group d helpers: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

d = load(7, "lib_d")


def test_legendre_by_hand():
    assert d.legendre(2, 1.0) == pytest.approx(1.0)
    assert d.legendre(2, 0.0) == pytest.approx(-0.5)
    assert d.legendre(3, 1.0) == pytest.approx(1.0)
    for l in range(4):
        assert d.overlap(l, l) == pytest.approx(2 / (2 * l + 1))
    assert d.overlap(0, 2) == pytest.approx(0.0, abs=1e-14)
    assert d.overlap(1, 3) == pytest.approx(0.0, abs=1e-14)


def test_exp_expansion_by_hand():
    # a0 = sinh 1, a1 = 3/e, a2 = (5/2)(3 (e - 5/e) - (e - 1/e))/2
    e = math.e
    assert d.coefficient(np.exp, 0) == pytest.approx(math.sinh(1))
    assert d.coefficient(np.exp, 1) == pytest.approx(3 / e)
    a2 = 2.5 * (3 * (e - 5 / e) - (e - 1 / e)) / 2
    assert d.coefficient(np.exp, 2) == pytest.approx(a2)


def test_mu_bar():
    for a in (1, 2, 9, 12, 27, 238):
        assert d.mu_bar_numeric(a) == pytest.approx(2 / (3 * a), rel=1e-6)
    # hydrogen: cos(theta_cm / 2) averaged = 2/3
    assert d.cos_lab(1.0, 1.0) == pytest.approx(1.0)
    assert d.cos_lab(1.0, 0.0) == pytest.approx(math.sqrt(0.5))


def test_transport_dispersion():
    # c = 0.99: kappa^2 ~ 0.02976 (series 1 = c (1 + k^2/3 + k^4/5 + ...))
    k = d.kappa_exact(0.99)
    assert 0.99 / (2 * k) * math.log((1 + k) / (1 - k)) == pytest.approx(1.0)
    assert k * k == pytest.approx(0.02976, abs=2e-5)
    b = d.buckling_exact(1.3)
    assert 1.3 * math.atan(b) / b == pytest.approx(1.0)
    assert d.d_ratio(0.99) == pytest.approx(1.0081, abs=2e-4)
    # small 1 - c: exact and Fick agree
    assert d.d_ratio(0.9999) == pytest.approx(1.0, abs=1e-4)


def test_partial_currents():
    jp, jm = d.partial_currents_p1(4.0, 1.0)
    assert (jp, jm) == (1.5, 0.5)
    assert jp - jm == pytest.approx(1.0)


def test_awr_is_mass_ratio_not_mass_number():
    # A = atomic weight / m_n(u); m_n = 939.56542052/931.49410242 u
    m_n = 939.56542052 / 931.49410242
    assert d.awr("C") == pytest.approx(12.011 / m_n, rel=1e-9)
    assert d.awr("H") == pytest.approx(1.008 / m_n, rel=1e-9)
    assert 2 / (3 * d.awr("C")) == pytest.approx(0.05599, abs=1e-5)
