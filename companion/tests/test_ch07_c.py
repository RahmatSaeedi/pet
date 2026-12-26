"""Chapter 7, lessons c: hand-checked tests of lib_c (pure helpers)."""
import math

import pytest

from homayoun.chapters import load

c = load(7, "lib_c")


def test_uncollided_water_by_hand():
    # Lamarsh Table II.3 water: 0.03343 (103 + 0.664) = 3.4655 /cm
    st = c.sigma_t(0.03343, 103.0, 0.664)
    assert st == pytest.approx(3.46549, rel=1e-5)
    assert c.uncollided(st, 1.0) == pytest.approx(math.exp(-3.46549), rel=1e-5)
    assert c.uncollided(st, 0.0) == 1.0


def test_mu_moments_by_hand():
    assert c.mu_power_integral(0) == 2.0
    assert c.mu_power_integral(1) == 0.0
    assert c.mu_power_integral(2) == pytest.approx(2 / 3)
    assert c.mu_power_integral(4) == pytest.approx(2 / 5)
    # psi = (1 + mu)^2 = 1 + 2 mu + mu^2: phi = 8/3, J = 4/3, m2 = 16/15
    coeffs = c.poly_square(1.0, 1.0)
    assert coeffs == [1.0, 2.0, 1.0]
    assert c.slab_moment(coeffs, 0) == pytest.approx(8 / 3)
    assert c.slab_moment(coeffs, 1) == pytest.approx(4 / 3)
    assert c.slab_moment(coeffs, 2) == pytest.approx(16 / 15)
    assert c.p1_closure_error(coeffs) == pytest.approx((8 / 9 - 16 / 15) / (16 / 15))
    # a linear psi satisfies the P1 closure exactly
    assert c.p1_closure_error([1.0, 0.1]) == pytest.approx(0.0, abs=1e-15)


def test_boxes():
    vol, surf = c.cube_divergence_check()
    assert vol == pytest.approx(1.5, rel=1e-12)
    assert surf == 1.5
    exact, num = c.directional_check()
    assert exact == pytest.approx(3 / math.sqrt(2))
    assert num == pytest.approx(exact, rel=1e-4)


def test_storage():
    cells, nbytes = c.phase_space_storage(100, 100, 200)
    assert cells == 2 * 10 ** 10
    assert nbytes == 1.6e11
