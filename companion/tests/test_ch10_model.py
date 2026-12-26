"""Chapter 10 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(10, "model")

# a simple fuel and reflector with round numbers (cm, 1/cm)
F = m.Mat("f", D1=1.0, D2=0.5, Sa1=0.01, Sa2=0.1, S12=0.02, nSf1=0.0, nSf2=0.2)
R = m.Mat("r", D1=1.0, D2=0.2, Sa1=0.0, Sa2=0.02, S12=0.05)


def test_kinf_and_lengths_by_hand():
    # k_inf = (0 + 0.2*0.02/0.1)/(0.01+0.02) = 0.04/0.03
    assert m.kinf(F) == pytest.approx(4 / 3)
    l1, l2, m2 = m.lengths(F)
    assert l1 == pytest.approx(1.0 / 0.03)
    assert l2 == pytest.approx(5.0)
    assert m2 == pytest.approx(1 / 0.03 + 5)
    assert m.spectral_ratio_inf(F) == pytest.approx(0.2)


def test_bare_k_limits_and_roots():
    assert m.k_bare(F, 0.0) == pytest.approx(m.kinf(F))
    # with nuSf1 = 0 the two-group k is k_inf/((1+L1^2B^2)(1+L2^2B^2)) exactly
    for b2 in (1e-3, 5e-3, 2e-2):
        assert m.k_bare(F, b2) == pytest.approx(m.k_one_group_product(F, b2))
    mu2, nu2 = m.bucklings(F, 1.0)
    assert m.k_bare(F, mu2) == pytest.approx(1.0)
    assert m.k_bare(F, -nu2) == pytest.approx(1.0)
    assert mu2 > 0 and nu2 > 0


def test_coupling_is_infinite_ratio_at_zero_buckling():
    assert m.coupling(F, 0.0) == pytest.approx(m.spectral_ratio_inf(F))


def test_geometry():
    assert m.cylinder_buckling(10.0, 1e12) == pytest.approx((m.J0_ZERO / 10) ** 2)
    assert m.cylinder_radius(m.cylinder_buckling(20.0, 80.0), 80.0) == pytest.approx(20.0)
    assert m.chopped_cosine_avg(1e-9, 76.0) == pytest.approx(1.0)
    # full cosine over the extrapolated height: 2/pi
    assert m.chopped_cosine_avg(76.0, 76.0) == pytest.approx(2 / math.pi)


def test_one_group_savings_limits():
    # thin reflector: delta -> (Dc/Dr) T for small B
    assert m.one_group_savings_small(1.0, 1.0, 10.0, 0.01) == pytest.approx(0.01, rel=1e-4)
    assert m.one_group_savings(1.0, 1.0, 5.0, 1e-6, math.inf) == pytest.approx(5.0, rel=1e-6)


def test_reflector_particular_solution():
    k1, k2, sr = m.reflector_params(R)
    # -D2 sr k1^2 + Sa2 sr = S12
    assert -R.D2 * sr * k1 ** 2 + R.Sa2 * sr == pytest.approx(R.S12)


def test_reflected_slab_without_reflector_contrast_is_bare():
    # a "reflector" identical to the fuel would not be a reflector; instead
    # check that a vanishing reflector gives the bare critical half-width
    a_bare = math.pi / (2 * math.sqrt(m.critical_buckling(F)))
    a_thin = m.slab_critical_halfwidth(F, R, 1e-6)
    assert a_thin == pytest.approx(a_bare, rel=1e-4)
    assert m.slab_savings_two_group(F, R, 30.0) > 0


def test_fd_bare_slab_matches_analytic():
    a = 40.0
    sol = m.fd_solve([(F, a)], "slab", 0.1, 0.0, "zero", 1e-11)
    exact = m.k_bare(F, (math.pi / (2 * a)) ** 2)
    assert sol.k == pytest.approx(exact, abs=2e-5)


def test_fd_reflective_boundary_gives_kinf():
    sol = m.fd_solve([(F, 10.0)], "slab", 0.5, 0.0, "reflective", 1e-12)
    assert sol.k == pytest.approx(m.kinf(F), rel=1e-9)
    assert np.allclose(sol.phi2 / sol.phi1, m.spectral_ratio_inf(F))


def test_fd_reflected_slab_matches_determinant():
    a, t = 25.0, 20.0
    k_an = m.slab_k(F, R, a, t)
    sol = m.fd_solve([(F, a), (R, t)], "slab", 0.05, 0.0, "zero", 1e-11)
    assert sol.k == pytest.approx(k_an, abs=5e-5)


def test_transverse_and_extra_absorption():
    t = m.with_transverse(F, 0.01)
    assert t.Sa1 == pytest.approx(0.02) and t.Sa2 == pytest.approx(0.105)
    assert m.k_bare(t, 0.0) == pytest.approx(m.k_bare(F, 0.01))
    e = m.with_extra_absorption(R, 0.01)
    assert e.Sa2 == pytest.approx(0.03)


def test_collapse_two_groups_is_identity():
    # two groups collapsed to two groups returns the same constants
    res = m.collapse_infinite([0.01, 0.1], [[1, 2, 0.02]], [1.0, 0.0], 1)
    assert res["S12"] == pytest.approx(0.02)
    assert res["Sa1"] == pytest.approx(0.01)
    assert res["Sa2"] == pytest.approx(0.1)


def test_reactivity_and_richardson():
    assert m.reactivity(1.0, 1.0) == 0.0
    assert m.reactivity(1.25, 1.0) == pytest.approx(0.2)
    # e = c h^2: results 1+4c, 1+c, 1+c/4 -> order 2
    assert m.richardson_order(1.04, 1.01, 1.0025) == pytest.approx(2.0)


def test_peak_position_parabola():
    x = np.linspace(0, 10, 101)
    y = -(x - 6.03) ** 2
    xp, yp = m.peak_position(x, y, 2.0)
    assert xp == pytest.approx(6.03, abs=1e-9)
    assert yp == pytest.approx(0.0, abs=1e-9)


# ------------------------------------------------------ v4 additions

def test_reduced_determinant_has_the_same_root_as_the_4x4():
    t = 30.0
    a_c = m.slab_critical_halfwidth(F, R, t)
    assert m.slab_reduced_det(F, R, a_c, t) == pytest.approx(0.0, abs=1e-10)
    # the sign changes across the root, like the 4x4 determinant
    lo, hi = m.slab_reduced_det(F, R, 0.9 * a_c, t), \
        m.slab_reduced_det(F, R, 1.1 * a_c, t)
    assert lo * hi < 0


def test_slab_amplitudes_satisfy_interface_continuity():
    t = 30.0
    a = 12.0
    k = m.slab_k(F, R, a, t)
    amp = m.slab_amplitudes(F, R, a, t, k)
    x = np.array([0.0, a - 1e-7, a + 1e-7])
    p1, p2 = m.slab_fluxes(F, R, a, t, x, k)
    assert p1[0] == pytest.approx(1.0)
    assert amp["phi1_a"] == pytest.approx(p1[1], rel=1e-5)
    assert amp["phi2_a"] == pytest.approx(p2[2], rel=1e-5)


def test_reflector_peak_formula_is_a_stationary_point():
    k1, k2, sr = m.reflector_params(R)
    F_, G_ = 1.0, -2.0 * sr          # a thermal deficit at the interface
    y = m.reflector_peak_semi_inf(R, F_, G_)
    d = -k2 * G_ * math.exp(-k2 * y) - k1 * sr * F_ * math.exp(-k1 * y)
    assert d == pytest.approx(0.0, abs=1e-12)


def test_reflected_cylinder_tends_to_bare_for_thin_reflector():
    from scipy.special import j0
    rad = 40.0
    k_thin = m.cyl_k(F, R, rad, 1e-4)
    k_bare = m.k_bare(F, (m.J0_ZERO / (rad + 1e-4)) ** 2)
    assert k_thin == pytest.approx(k_bare, rel=1e-4)
    assert m.cyl_k(F, R, rad, 30.0) > k_thin


def test_trap_interior_reproduces_surface_values():
    w = m.Mat("w", D1=1.15, D2=0.165, Sa1=5e-4, Sa2=0.018, S12=0.052)
    p1, p2 = m.trap_interior(w, 4.0, 0.9, 0.5, 4.0)
    assert p1 == pytest.approx(0.9) and p2 == pytest.approx(0.5)


def test_depression_fit_recovers_sigma_eff():
    se = 0.05
    d = [0.002, 0.01, 0.05]
    r = [1 / (1 + x / se) for x in d]
    assert m.depression_fit(d, r) == pytest.approx(se)


# ---------------------------------- v5, round two: numbers the text prints

def test_three_published_calculations():
    w = load(10, "lessons_w")
    ratio = {name: c / f for name, _, f, _, c, _ in w.labs()}
    assert ratio["ANL"] == pytest.approx(2.5852 / 0.44719, rel=1e-4)
    assert ratio["EIR"] == pytest.approx(6.190, abs=1e-3)
    assert ratio["CNEA"] == pytest.approx(5.699, abs=1e-3)
    assert max(ratio.values()) / min(ratio.values()) == pytest.approx(
        1.086, abs=1e-3)


def test_burnup_map_moves_the_centre_ratio_to_the_published_range():
    w = load(10, "lessons_w")
    uniform = w.burnup_rings([(25, 24.2)])
    rings = w.burnup_rings([(7, 45), (10, 25), (8, 5)])
    assert uniform[1] == pytest.approx(6.37, abs=0.01)
    assert rings[1] == pytest.approx(5.82, abs=0.01)
    assert rings[0] == pytest.approx(1.034, abs=1e-3)
    assert 5.699 < rings[1] < 6.190


def test_graphite_share_of_the_perimeter():
    t = load(10, "we3_trap")
    # 8 positions of 8.1 cm out of 2 (6 x 8.1 + 5 x 7.7) cm
    assert t.graphite_perimeter_fraction() == pytest.approx(64.8 / 174.2)


def test_trap_boundary_thermal_flux():
    d = load(10, "deliverables")
    assert d.trap_face_phi2() == pytest.approx(2.716, abs=1e-3)


def test_net_thermal_current_of_the_trap_changes_sign():
    w = load(10, "lessons_w")
    assert w.trap_currents(0.2)["out"] > 0 > w.trap_currents(0.25)["out"]


def test_slab_numbers_of_the_reflector_lessons():
    s = load(10, "slabcase")
    fuel, refl = s.mats()
    water, graphite = refl["water"], refl["graphite"]
    assert m.slab_critical_halfwidth(fuel, water, 10.0) == pytest.approx(
        6.54, abs=0.005)
    # thick graphite: the thermal peak lies deeper and is higher
    out = {}
    for t in (24.3, 100.0):
        k = m.slab_k(fuel, graphite, 15.0, t)
        y = np.linspace(0, t, int(round(t / 0.02)) + 1)
        p2 = m.slab_fluxes(fuel, graphite, 15.0, t, 15.0 + y + 1e-12, k)[1]
        out[t] = (y[int(np.argmax(p2))], p2.max() / p2[0])
    assert out[24.3][0] == pytest.approx(2.3, abs=0.1)
    assert out[24.3][1] == pytest.approx(1.02, abs=0.005)
    assert out[100.0][0] == pytest.approx(9.8, abs=0.1)
    assert out[100.0][1] == pytest.approx(1.21, abs=0.005)
