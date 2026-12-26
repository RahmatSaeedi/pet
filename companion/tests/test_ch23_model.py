"""Chapter 23 model tests: hand-checkable cases of every formula family."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(23, "model")


def test_separation_energy_deuteron():
    # Delta(n) 8.07131806, Delta(H-1) 7.288971064, Delta(H-2) 13.135722895 MeV
    assert m.separation_energy(13.135722895, 7.288971064, 8.07131806) == pytest.approx(2.22457, abs=1e-5)


def test_way_wigner_integral_of_burst():
    # c[t^-0.2 - (t+T)^-0.2] equals the integral of the burst response 0.2 c s^-1.2
    t, big_t = 10.0, 1000.0
    s = np.linspace(t, t + big_t, 200001)
    num = np.trapezoid(m.way_wigner_rate(s), s)
    assert m.way_wigner(t, big_t) == pytest.approx(num, rel=1e-6)


def test_kernel_normalised_and_sphere_hole():
    mu = 0.05
    r = np.linspace(1e-4, 600.0, 600001)
    total = np.trapezoid(m.kernel_point(mu, r) * 4 * math.pi * r ** 2, r)
    assert total == pytest.approx(1.0, rel=1e-4)
    # outside a sphere of radius a: exp(-mu a)
    a = 4.0
    rr = np.linspace(a, 800.0, 400001)
    out = np.trapezoid(m.kernel_point(mu, rr) * 4 * math.pi * rr ** 2, rr)
    assert out == pytest.approx(m.sphere_hole_factor(mu, a), rel=1e-4)


def test_annulus_whole_space_is_one():
    assert m.annulus_centre_factor(0.06, 1e-6, 500.0, n_r=20000) == pytest.approx(1.0, abs=1e-4)


def test_mean_loss_fraction_hydrogen_and_heavy():
    assert m.mean_loss_fraction(1.0) == pytest.approx(0.5)
    a = 126.0
    assert m.mean_loss_fraction(a) == pytest.approx(2 * a / (a + 1) ** 2)


def test_solid_cylinder_and_linear_rate():
    q3, r, k = 2.0e7, 0.006, 2.0
    dt = m.solid_cylinder_dt(q3, r, k)
    assert dt == pytest.approx(q3 * r * r / 8.0)
    assert dt == pytest.approx(m.linear_heat_rate(q3, r) / (4 * math.pi * k))


def test_shell_with_source_reduces():
    # no own source -> ln law; thin shell -> slab
    assert m.shell_with_source_dt(0.0, 0.01, 0.011, 100.0, 500.0) == pytest.approx(
        500.0 * math.log(1.1) / (2 * math.pi * 100.0))
    q3, r1, r2, k = 1e7, 0.010, 0.0100001, 50.0
    dt = m.shell_with_source_dt(q3, r1, r2, k)
    assert dt == pytest.approx(q3 * (r2 - r1) ** 2 / (2 * k), rel=1e-3)


def test_radial_fv_matches_analytic():
    q3, r, k, h, tb = 3.0e7, 0.006, 3.0, 2.0e4, 40.0
    lay = [m.Layer("t", r, k, q3, 120)]
    rc, t, it = m.radial_fv(lay, h, tb)
    exact = m.solid_cylinder_profile(q3, r, k, rc, tb + q3 * r / (2 * h))
    assert np.max(np.abs(t - exact)) < 1e-3 * (exact[0] - tb)


def test_gap_and_jump():
    assert m.h_gas(0.15, 50e-6, 0.0, 0.0) == pytest.approx(3000.0)
    # helium, 500 K, 1 bar, a = 0.3: hand value 3.87 um (chapter text)
    g = m.jump_distance(0.2223, 500.0, 1.0e5, 0.0040026, 0.30)
    assert g == pytest.approx(3.87e-6, rel=5e-3)
    # perfect accommodation halves (2-a)/a from 1 ... check the factor
    assert m.jump_distance(0.2223, 500.0, 1.0e5, 0.0040026, 1.0) == pytest.approx(g / (1.7 / 0.3))


def test_radiation_linearised():
    e = m.eps_effective(0.8, 0.1)
    assert e == pytest.approx(1 / (1 / 0.8 + 1 / 0.1 - 1))
    assert m.h_radiation(e, 600.0, 590.0) == pytest.approx(m.h_radiation_linear(e, 595.0), rel=1e-3)


def test_kirchhoff_linear_inverse():
    k0, beta, tref = 2.0, -1e-3, 40.0
    t = 300.0
    theta = (t - tref) + beta * (t - tref) ** 2 / 2
    assert m.kirchhoff_linear(theta, k0, beta, tref) == pytest.approx(t)


def test_dittus_boelter_and_margin():
    assert m.dittus_boelter(1.0e4, 1.0) == pytest.approx(0.023 * 1e4 ** 0.8)
    assert m.screening_margin(700.0, 500.0, 50.0) == (200.0, 4.0)
    assert m.linear_uncertainty([30.0, 40.0], [1.0, 1.0]) == pytest.approx(50.0)


def test_landauer_limits():
    # empty pores: kappa_s (1 - 3P/2); gas as conductive as the solid: no change
    assert m.porosity_landauer(2.0, 0.3, 0.0) == pytest.approx(1.1, rel=1e-12)
    assert m.porosity_landauer(1.7, 0.4, 1.7) == pytest.approx(1.7, rel=1e-12)
    # below Maxwell-Eucken for the same empty pores (pores may join)
    assert m.porosity_landauer(2.0, 0.3) < m.porosity_maxwell_eucken(2.0, 0.3)


def test_ring_factor_uniform_and_rim_peaked():
    pm = load(23, "l_photon_mc")
    assert pm._factor(np.ones(10)) == pytest.approx(1.0, rel=1e-12)
    # heat made nearer the surface has a shorter way out: factor below one
    assert pm._factor(np.linspace(0.8, 1.3, 10)) < 1.0


def test_self_shield_limits():
    nm = load(23, "l_neutron")
    assert nm.self_shield(1e-6) == pytest.approx(1.0, abs=1e-4)
    assert nm.self_shield(3.0) < nm.self_shield(1.0) < 1.0


def test_own_reactions_are_counted_and_published():
    """Ruling P5: the own reactions of Cu and MoO3 are computed, never a zero;
    the hand-over and the rebuilt sources agree."""
    import json
    import os
    here = os.path.dirname(os.path.dirname(__file__))
    with open(os.path.join(here, "ch23", "expected", "handover.json"), encoding="utf-8") as fh:
        ho = json.load(fh)
    for name in ("MoO3", "Cu"):
        assert ho[f"capsule.{name}.heating"]["value"] > 0.0
    with open(os.path.join(here, "ch23", "expected", "l_source_q.txt"), encoding="utf-8") as fh:
        rows = {ln.split()[0]: [float(x) for x in ln.split()[1:5]] for ln in fh
                if ln.split() and ln.split()[0] in ("MoO3", "Cu")}
    for name in ("MoO3", "Cu"):
        gamma, neutron, local, total = rows[name]
        assert local > 0.1                                   # computed from evaluated data, not a zero
        assert total == pytest.approx(gamma + neutron + local, abs=2e-3)
        assert total == pytest.approx(ho[f"capsule.{name}.heating"]["value"], abs=2e-3)


def test_puzzle_has_two_answers():
    """Ruling S2-S4: the helium/argon difference is published for the cold and the hot gap."""
    import json
    import os
    here = os.path.dirname(os.path.dirname(__file__))
    with open(os.path.join(here, "ch23", "expected", "handover.json"), encoding="utf-8") as fh:
        ho = json.load(fh)
    cold = ho["capsule.TeO2.centre_difference_Ar_He.gap_as_assembled"]["value"]
    hot = ho["capsule.TeO2.centre_difference_Ar_He.gap_expanded"]["value"]
    assert cold == pytest.approx(115.0, abs=1.0)
    assert hot == pytest.approx(99.0, abs=1.0)
    assert hot < cold
