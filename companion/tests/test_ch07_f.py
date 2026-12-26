"""Chapter 7, group f (boundary conditions): hand-checked tests."""
import math

import pytest

from homayoun.chapters import load

f = load(7, "lib_f")
m = load(7, "model")


def test_albedo_round_trip_and_limits():
    assert f.albedo_from_ratio(0.0) == pytest.approx(1.0)      # reflector
    assert f.albedo_from_ratio(0.5) == pytest.approx(0.0)      # Marshak
    for a in (0.0, 0.3, 0.798, 0.95):
        assert f.albedo_from_ratio(f.ratio_from_albedo(a)) == pytest.approx(a)


def test_semi_infinite_water_albedo_by_hand():
    # water D 0.16, L 2.85: 2D/L = 0.11228 -> (1-0.11228)/(1+0.11228) = 0.79811
    g = f.reflector_ratio(0.16, 2.85)
    assert f.albedo_from_ratio(g) == pytest.approx(0.88772 / 1.11228, rel=1e-4)
    assert f.albedo_from_ratio(g) == pytest.approx(m.albedo_slab(0.16, 2.85))


def test_finite_slab_ratio_matches_model():
    d, ell, a = 0.7906, 55.68, 31.685
    g = f.reflector_ratio(d, ell, a)
    assert g == pytest.approx(d / ell / math.tanh(a / ell))
    assert f.albedo_from_ratio(g) == pytest.approx(m.albedo_slab(d, ell, a))


def test_interface_flux_limits():
    # a perfectly reflecting neighbour (gamma = 0) leaves the infinite value
    phi, j, a = f.interface_flux(1e6, 0.0197, 0.16, 2.85, 10.0, 0.0)
    assert phi == pytest.approx(1e6 / 0.0197)
    assert j == 0.0 and a == pytest.approx(0.0)
    # gamma = D/L of the water itself: hand value with coth(10/2.85)
    g = 0.16 / 2.85
    coth = 1 / math.tanh(10 / 2.85)
    phi, _, _ = f.interface_flux(1e6, 0.0197, 0.16, 2.85, 10.0, g)
    assert phi == pytest.approx(1e6 / 0.0197 / (1 + coth))


def test_marshak_zero():
    assert f.marshak_zero(0.16) == pytest.approx(0.32)
