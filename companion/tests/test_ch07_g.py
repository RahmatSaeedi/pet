"""Chapter 7, lessons g (bare reactors): hand-checked tests of lib_g."""
import math

import pytest

from homayoun.chapters import load

g = load(7, "lib_g")


def test_j0_coefficients_by_hand():
    # a_k = -a_(k-1)/(4k^2): 1, -1/4, 1/64, -1/2304, 1/147456
    assert g.j0_coeff(0) == 1.0
    assert g.j0_coeff(1) == pytest.approx(-1 / 4)
    assert g.j0_coeff(2) == pytest.approx(1 / 64)
    assert g.j0_coeff(3) == pytest.approx(-1 / 2304)
    assert g.j0_coeff(4) == pytest.approx(1 / 147456)


def test_j0_series_values():
    # J0(2): 1 - 1 + 1/4 - 1/36 + 1/576 - ... = 0.2238908 (tables)
    assert g.j0_series(2.0, 3) == pytest.approx(0.25)
    assert g.j0_series(2.0) == pytest.approx(0.2238908, abs=1e-7)
    assert g.j0_series(0.0) == 1.0


def test_first_zero_and_j1():
    z = g.j0_first_zero()
    assert z == pytest.approx(2.404825558, abs=1e-9)
    assert g.j1_series(z) == pytest.approx(0.5191475, abs=1e-6)
    # integral of x J0 from 0 to z equals z J1(z)
    assert g.int_x_j0(z) == pytest.approx(z * g.j1_series(z), rel=1e-8)


def test_bisect_simple():
    root, n = g.bisect(lambda x: x * x - 2.0, 1.0, 2.0, tol=1e-10)
    assert root == pytest.approx(math.sqrt(2.0), abs=1e-9)
    assert n == math.ceil(math.log2(1.0 / 1e-10))


def test_slab_modes():
    # critical fundamental: k_1 = 1 when (pi/a)^2 = (k_inf - 1)/L^2
    kinf, l2 = 1.2, 400.0
    a = math.pi / math.sqrt((kinf - 1) / l2)
    assert g.slab_mode_k(kinf, l2, a, 1) == pytest.approx(1.0)
    # n = 2: 1 + L^2 B_2^2 = 1 + 4 (k_inf - 1) = 1.8
    assert g.slab_mode_k(kinf, l2, a, 2) == pytest.approx(1.2 / 1.8)
    # alpha_n = v D (B_1^2 - B_n^2) when the fundamental is critical
    d, sa = 1.0, 1.0 / l2
    nusf = kinf * sa
    b12 = (math.pi / a) ** 2
    assert g.mode_rate(1.0, d, sa, nusf, a, 1) == pytest.approx(0.0, abs=1e-15)
    assert g.mode_rate(1.0, d, sa, nusf, a, 3) == pytest.approx(-8 * d * b12)


def test_sphere_centre_limit():
    assert g.sphere_shape(0.0, 0.5) == 0.5
    assert g.sphere_shape(1e-6, 0.5) == pytest.approx(0.5)
