"""Chapter 7, lessons b: hand-checked tests of lib_b (pure functions)."""
import math

import pytest

from homayoun.chapters import load

b = load(7, "lib_b")


def test_direction_is_unit():
    x, y, z = b.direction(0.3, 1.1)
    assert x == pytest.approx(0.3)
    assert x * x + y * y + z * z == pytest.approx(1.0)


def test_angular_integrals_by_hand():
    assert b.angular_integral(lambda m, w: 1 + 0 * m) == pytest.approx(4 * math.pi)
    assert b.angular_integral(lambda m, w: m) == pytest.approx(0.0, abs=1e-12)
    assert b.angular_integral(lambda m, w: m * m) == pytest.approx(4 * math.pi / 3, rel=1e-5)


def test_isotropic_partial_current_is_quarter():
    phi = 4.0 * math.pi
    jp, jm = b.partial_currents(lambda m, w: 1.0 + 0 * m)
    assert jp == pytest.approx(phi / 4, rel=1e-6)
    assert jm == pytest.approx(phi / 4, rel=1e-6)


def test_linear_psi():
    phi, eps = 1.0, 0.03
    jp, jm = b.partial_currents(b.linear_psi(phi, eps))
    assert jp == pytest.approx(phi / 4 * (1 + 2 * eps / 3), rel=1e-6)
    assert jp - jm == pytest.approx(eps * phi / 3, rel=1e-5)


def test_cones():
    assert b.cone_fraction(60.0) == pytest.approx(0.25)
    assert b.cone_fraction(180.0) == pytest.approx(1.0)
    assert b.crossing_cone_fraction(90.0) == pytest.approx(1.0)
    assert b.crossing_cone_fraction(30.0) == pytest.approx(0.25)
