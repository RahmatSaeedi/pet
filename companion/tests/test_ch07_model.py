"""Chapter 7 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(7, "model")
sn = load(7, "sn")


def test_parameters_by_hand():
    assert m.maxwell_factor() == pytest.approx(0.886227, rel=1e-6)
    assert m.mu_bar(12) == pytest.approx(2 / 36)
    # graphite from Lamarsh Table II.3 by hand: 0.08023 (0.0034 + 4.75 (1 - 1/18))
    s_tr = m.sigma_tr(0.08023, 4.75, 0.0034, 12)
    assert s_tr == pytest.approx(0.08023 * (0.0034 + 4.75 * (1 - 1 / 18)))
    assert m.diffusion_coefficient(1.0) == pytest.approx(1 / 3)
    d, sa, ell = m.scale_density(0.84, 2.4e-4, 1.6, 1.7)
    assert d == pytest.approx(0.84 * 1.6 / 1.7)
    assert sa == pytest.approx(2.4e-4 * 1.7 / 1.6)
    assert ell == pytest.approx(math.sqrt(0.84 / 2.4e-4) * 1.6 / 1.7)
    assert m.extrapolation_distance(1.0, 2 / 3) == pytest.approx(2.0)


def test_kernels():
    # Lamarsh Example 5.6: 1e7 n/s, water D = 0.16, L = 2.85, r = 15 cm -> 1.72e3
    assert m.point_source_flux(15.0, 1e7, 0.16, 2.85) == pytest.approx(1.72e3, rel=3e-3)
    assert m.absorbed_beyond(0.0, 3.0) == pytest.approx(1.0)
    r = m.radius_containing(0.5, 1.0)
    assert 1 - (1 + r) * math.exp(-r) == pytest.approx(0.5)
    # plane source: total absorption equals the source
    x = np.linspace(-200, 200, 400001)
    phi = m.plane_source_flux(x, 1.0, 0.16, 2.85)
    assert np.trapezoid(phi * 0.16 / 2.85 ** 2, x) == pytest.approx(1.0, rel=1e-4)


def test_albedo_limits():
    # semi-infinite: (1 - 2D/L)/(1 + 2D/L); thin slab -> 0 albedo is -1? no:
    # a -> 0 makes coth -> inf, alpha -> -1 is unphysical; use a moderate slab
    assert m.albedo_slab(0.16, 2.85) == pytest.approx((1 - 0.32 / 2.85) / (1 + 0.32 / 2.85))
    assert m.albedo_slab(0.16, 2.85, 100.0) == pytest.approx(m.albedo_slab(0.16, 2.85))
    assert m.albedo_slab(0.84, 59.0, 10.0) < m.albedo_slab(0.84, 59.0, 50.0)
    assert m.albedo_to_ratio(0.0) == pytest.approx(0.5)
    assert m.albedo_to_ratio(1.0) == pytest.approx(0.0)


def test_buckling_and_shapes():
    assert m.buckling("slab", math.pi) == pytest.approx(1.0)
    assert m.buckling("fcyl", m.J0_ZERO, math.pi) == pytest.approx(2.0)
    assert m.peak_to_average("slab") == pytest.approx(1.5708, rel=1e-4)
    assert m.peak_to_average("sphere") == pytest.approx(3.290, rel=1e-3)
    assert m.peak_to_average("cylinder") == pytest.approx(2.316, rel=1e-3)
    assert m.peak_to_average("box") == pytest.approx(3.875, rel=1e-3)
    r, h = m.min_volume_cylinder(1.0)
    assert h / r == pytest.approx(math.pi / m.J0_ZERO * math.sqrt(2), rel=1e-12)
    assert m.buckling("fcyl", r, h) == pytest.approx(1.0)
    # d = 0 recovers the closed forms
    rad, ax = m.fcyl_average_factors(10.0, 20.0, 0.0)
    assert 1 / (rad * ax) == pytest.approx(m.peak_to_average("fcyl"))
    assert 1 / m.slab_average_factor(5.0, 0.0) == pytest.approx(math.pi / 2)
    assert 1 / m.sphere_average_factor(5.0, 0.0) == pytest.approx(math.pi ** 2 / 3)


def test_lamarsh_example_6_3():
    # Pu-239/Na sphere: k_inf 2.61, D 3.21, L2 384, R_ext 49.5, R 42.7
    s_a = 0.00395 * 2.11 + 0.0234 * 0.0008
    nusf = 0.00395 * 1.85 * 2.98
    d = 1 / (3 * (0.00395 * 6.8 + 0.0234 * 3.3))
    b2 = (nusf / s_a - 1) / (d / s_a)
    r_ext = m.critical_size("sphere", b2)
    assert d == pytest.approx(3.21, abs=0.01)
    # Lamarsh prints 49.5 and 42.7; pi sqrt(384/1.61) = 48.5 by hand, so the
    # printed radii are 1 cm too large (arithmetic slip in the example)
    assert r_ext == pytest.approx(math.pi * math.sqrt(384 / 1.61), abs=0.1)
    assert r_ext - 2.13 * d == pytest.approx(41.7, abs=0.1)


def test_one_group_identities():
    assert m.k_one_group(0.2, 0.1, 1.0, 0.0) == pytest.approx(2.0)
    kinf, m2 = 1.5, 50.0
    b2 = m.material_buckling(kinf, m2)
    assert m.kinf_needed(b2, m2) == pytest.approx(kinf)
    assert kinf * m.non_leakage(m2, b2) == pytest.approx(1.0)


def test_thomas():
    rng = np.random.default_rng(1)
    n = 7
    lo, up = rng.random(n), rng.random(n)
    di = 3 + rng.random(n)
    a = np.diag(di) + np.diag(up[:-1], 1) + np.diag(lo[1:], -1)
    b = rng.random(n)
    assert m.thomas(lo, di, up, b) == pytest.approx(np.linalg.solve(a, b))


def test_fd_source_slab_second_order():
    # uniform source, half slab [0, a/2] with reflection at 0 and phi = 0 at a/2
    d, sa, s, half = 1.0, 0.05, 1.0, 20.0
    ell = math.sqrt(d / sa)
    errs, hs = [], []
    for n in (20, 40, 80):
        mesh = m.Mesh("slab", [(half, n, {"D": d, "sa": sa, "s": s})])
        phi = m.solve_fixed_source(mesh, "reflect", "zero")
        exact = s / sa * (1 - np.cosh(mesh.x / ell) / math.cosh(half / ell))
        errs.append(np.max(np.abs(phi - exact)) / (s / sa))
        hs.append(half / n)
    assert m.order_of_accuracy(hs, errs) == pytest.approx(2.0, abs=0.1)


def test_fd_balance_and_interface_current():
    mesh = m.Mesh("slab", [(10.0, 50, {"D": 0.16, "sa": 0.0197, "s": 1.0}),
                           (20.0, 100, {"D": 0.84, "sa": 2.4e-4})])
    phi = m.solve_fixed_source(mesh, "reflect", "marshak")
    vol = mesh.volumes()
    absorbed = (mesh.sa * phi * vol).sum()
    leak = m.boundary_current(mesh, phi, "marshak")
    assert absorbed + leak == pytest.approx((mesh.s * vol).sum(), rel=1e-10)


def test_power_iteration_bare_slab_and_sphere():
    d, sa, nusf, half = 1.0, 0.05, 0.06, 30.0
    mesh = m.Mesh("slab", [(half, 300, {"D": d, "sa": sa, "nusf": nusf})])
    res = m.power_iteration(mesh, "reflect", "zero")
    exact = m.k_one_group(nusf, sa, d, m.buckling("slab", 2 * half))
    assert res["k"] == pytest.approx(exact, rel=2e-5)
    sph = m.Mesh("sph", [(40.0, 400, {"D": d, "sa": sa, "nusf": nusf})])
    r2 = m.power_iteration(sph, "reflect", "zero")
    assert r2["k"] == pytest.approx(m.k_one_group(nusf, sa, d, m.buckling("sphere", 40.0)), rel=2e-5)
    cyl = m.Mesh("cyl", [(40.0, 400, {"D": d, "sa": sa, "nusf": nusf})])
    r3 = m.power_iteration(cyl, "reflect", "zero")
    assert r3["k"] == pytest.approx(m.k_one_group(nusf, sa, d, m.buckling("cylinder", 40.0)), rel=2e-5)


def test_wielandt_same_k_fewer_iterations():
    d, sa, nusf, half = 1.0, 0.05, 0.06, 60.0
    mesh = m.Mesh("slab", [(half, 300, {"D": d, "sa": sa, "nusf": nusf})])
    a = m.power_iteration(mesh, "reflect", "zero")
    b = m.power_iteration(mesh, "reflect", "zero", shift=a["k"] + 0.02)
    assert b["k"] == pytest.approx(a["k"], rel=1e-7)
    assert b["it"] < a["it"]


def test_reflected_slab_analytic_vs_fd():
    core = {"D": 1.0, "sa": 0.05, "nusf": 0.06}
    refl = {"D": 1.0, "sa": 0.01}
    k_an = m.reflected_slab_k(0.06, 0.05, 1.0, 15.0, 1.0, 10.0, 40.0)
    mesh = m.Mesh("slab", [(15.0, 300, core), (40.0, 800, refl)])
    k_fd = m.power_iteration(mesh, "reflect", "zero")["k"]
    assert k_fd == pytest.approx(k_an, rel=2e-5)


def test_sn_infinite_medium_and_benchmark():
    # a thick reflecting slab of pure absorber + scatterer: phi -> S / Sigma_a
    sl = sn.Slab([(40.0, 200, {"st": 1.0, "ss": 0.5, "s": 1.0})], 8)
    phi = sl.fixed_source("reflect")
    assert phi[0] == pytest.approx(2.0, rel=1e-6)
    # LA-13511 Ua-1-0-SL: k = 1 at the benchmark half-thickness
    mat = {"st": 0.32640, "ss": 0.248064, "nusf": 2.70 * 0.065280}
    k, _ = sn.Slab([(2.872934, 200, mat)], 16).k_eigen("reflect")
    assert k == pytest.approx(1.0, abs=1e-5)


def test_sn_moments_balance():
    sl = sn.Slab([(5.0, 100, {"st": 1.0, "ss": 0.0, "s": 1.0})], 16)
    mom = sl.moments(sl.s, "reflect")
    # with no scattering phi0 equals the fixed-source solution; current is
    # zero at the reflecting face and leakage = source - absorption
    phi = sl.fixed_source("reflect")
    assert mom[0] == pytest.approx(phi, rel=1e-10)
    assert abs(mom[1][0]) < 0.02
    assert sl.current_right(phi) == pytest.approx(5.0 - (phi * sl.h).sum())
