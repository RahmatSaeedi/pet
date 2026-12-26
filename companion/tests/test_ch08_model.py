"""Chapter 8 model tests (hand-checked values; pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(8, "model")


def test_alpha_xi_hand_values():
    assert m.alpha(12) == pytest.approx((11 / 13) ** 2)
    assert m.xi(1) == 1.0
    # xi(12) = 1 + a ln a /(1-a) with a = 0.715976 -> 0.15776
    assert m.xi(12) == pytest.approx(0.15776, abs=1e-5)
    assert m.xi(238) == pytest.approx(0.008381, abs=2e-6)
    # large-A limit xi ~ 2/(A + 2/3)
    assert m.xi(238) == pytest.approx(2 / (238 + 2 / 3), rel=2e-3)


def test_collisions_hydrogen():
    # ln(2e6/0.0253) = 18.19 collisions in pure hydrogen
    assert m.collisions(2e6, 0.0253, 1.0) == pytest.approx(math.log(2e6 / 0.0253))


def test_pure_hydrogen_flux_is_flat_in_lethargy():
    u = m.make_mesh(1e4, 1.0, [(1.0, 0.01)])
    n = len(u) - 1
    src = np.zeros(n)
    src[0] = 1.0
    phi, q, _ = m.slowing_down(u, [(1.0, np.full(n, 0.7))], np.zeros(n), src)
    assert np.allclose(0.7 * phi[1:], 1.0, atol=1e-12)   # bin 0 holds the source
    assert q[-1] == pytest.approx(1.0)


def test_hydrogen_with_constant_absorption_ratio():
    # exact: q(u) = c exp(-(1-c) u), c = Ss/St, monoenergetic source
    u = m.make_mesh(1e4, 1.0, [(1.0, 0.002)])
    n = len(u) - 1
    src = np.zeros(n)
    src[0] = 1.0
    phi, q, _ = m.slowing_down(u, [(1.0, np.full(n, 1.0))], np.full(n, 0.05), src)
    c = 1 / 1.05
    assert q[-1] == pytest.approx(c * math.exp(-(1 - c) * u[-1]), rel=2e-3)


def test_carbon_asymptotic_flux():
    u = m.make_mesh(1e6, 1.0, [(1.0, 0.002)])
    n = len(u) - 1
    src = np.zeros(n)
    src[0] = 1.0
    phi, q, _ = m.slowing_down(u, [(12.0, np.full(n, 0.5))], np.zeros(n), src)
    assert m.xi(12) * 0.5 * phi[n // 2] == pytest.approx(1.0, abs=5e-3)
    assert q[-1] == pytest.approx(1.0, abs=1e-12)


def test_line_shape_limits_and_area():
    x = np.linspace(-2000, 2000, 400001)
    psi, chi = m.psi_chi(x, None)
    assert psi[200000] == pytest.approx(1.0)
    assert np.trapezoid(psi, x) == pytest.approx(math.pi, rel=1e-3)
    psi2, _ = m.psi_chi(x, 0.45)                       # Doppler keeps the area
    assert np.trapezoid(psi2, x) == pytest.approx(math.pi, rel=2e-3)
    psi3, _ = m.psi_chi(np.array([0.0]), 1e4)          # tiny Doppler width -> 0 K
    assert psi3[0] == pytest.approx(1.0, rel=1e-3)


def test_infinite_dilution_integral():
    # I_inf = pi/2 sigma0 Gg/E0 (U-238 6.674 eV: about 130 b)
    s0 = m.peak_sigma0(6.67428, 1.4923e-3, 22.711e-3, 236.0058)
    assert s0 == pytest.approx(2.426e4, rel=2e-3)
    assert m.ri_infinite(6.67428, 1.4923e-3, 22.711e-3, 236.0058) == pytest.approx(129.6, rel=2e-3)
    # NR closed form -> I_inf as beta -> infinity
    assert m.ri_nr_closed(6.67428, 1.4923e-3, 22.711e-3, 236.0058, 1e12) == pytest.approx(
        m.ri_infinite(6.67428, 1.4923e-3, 22.711e-3, 236.0058), rel=1e-5)


def test_escape_probability_units():
    # N = 1e21 /cm3, I = 50 b, xi Sigma_s = 1 /cm -> exp(-0.05)
    assert m.escape_probability(1e21, 50.0, 1.0) == pytest.approx(math.exp(-0.05))


def test_two_group_k_inf_closed_form():
    sa1, s12, sa2, nf1, nf2 = 0.01, 0.02, 0.1, 0.005, 0.2
    St = [sa1 + s12, sa2]
    S = [[0.0, s12], [0.0, 0.0]]
    k, phi = m.infinite_medium(St, S, [nf1, nf2], [1.0, 0.0])
    k_hand = (nf1 + nf2 * s12 / sa2) / (sa1 + s12)
    assert k == pytest.approx(k_hand)
    kp, _, hist = m.power_iteration(St, S, [nf1, nf2], [1.0, 0.0])
    assert kp == pytest.approx(k_hand)


def test_collapse_preserves_rates():
    phi = np.array([1.0, 2.0, 3.0])
    sa = np.array([0.1, 0.2, 0.3])
    flux, c = m.collapse(phi, {"sa": sa}, [[0, 1, 2]])
    assert flux[0] * c["sa"][0] == pytest.approx(np.dot(phi, sa))


def test_albedo_and_nonleakage():
    D, L = 0.16, 2.85
    thick = m.slab_albedo(D, L, 100.0)
    assert thick == pytest.approx((1 - 2 * D / L) / (1 + 2 * D / L))
    assert m.fast_nonleakage_age(0.0, 30.0) == 1.0
    assert m.fast_nonleakage_group(0.01, 30.0) == pytest.approx(1 / 1.3)
    assert m.buckling_box(1, 1, 1) == pytest.approx(3 * math.pi ** 2)


def test_slowing_down_time_scale():
    # 2 lam_s/xi (1/v1 - 1/v0); water-like lam_s = 0.73 cm, xi = 0.925
    t = m.slowing_down_time(0.73, 0.925, 2e6, 1.0)
    v1 = m.speed(1.0)
    assert t == pytest.approx(2 * 0.73 / 0.925 * (1 / v1 - 1 / m.speed(2e6)))
    assert 1e-7 < t < 1e-5


def test_one_collision_moments():
    # <E'/E> = (1 + alpha)/2; C-12 at 2 MeV: E'min 1.432 MeV, mean 1.716 MeV
    assert 2.0 * m.alpha(12) == pytest.approx(1.4320, abs=1e-4)
    assert 2.0 * m.mean_energy_ratio(12) == pytest.approx(1.7160, abs=1e-4)
    assert m.energy_ratio(1.0, 12) == pytest.approx(1.0)
    assert m.energy_ratio(-1.0, 12) == pytest.approx(m.alpha(12))
    rng = np.random.default_rng(1)
    mc = m.mc_collision(12.0, 100000, rng)
    assert mc["mean_log"] == pytest.approx(m.xi(12), abs=2e-3)
    assert np.allclose(mc["shares"], 0.25, atol=5e-3)


def test_hydrogen_chain_mean_vs_log():
    rng = np.random.default_rng(2)
    mc = m.mc_hydrogen_chain(5, 200000, rng)
    assert mc["mean_E"] == pytest.approx(0.5 ** 5, rel=0.02)    # <E> halves each time
    assert mc["geo_E"] == pytest.approx(math.exp(-5), rel=0.02)  # <ln E> drops by 1


def test_q_from_asymptotic_flux_is_source():
    for A in (2.0, 12.0, 238.0):
        x = m.xi(A)
        q = m.q_from_flux(A, 10.0, lambda E: 1.0 / (x * 0.3 * E),
                          lambda E: np.full_like(E, 0.3))
        assert q == pytest.approx(1.0, rel=1e-4)


def test_two_group_k_and_slab():
    c = dict(D1=1.448, D2=0.3069, Sa1=0.006935, Sa2=0.1241, nuSf1=0.006448,
             nuSf2=0.2287, S12=0.02374)
    k_hand = (0.006448 + 0.2287 * 0.02374 / 0.1241) / (0.006935 + 0.02374)
    assert m.two_group_k(c) == pytest.approx(k_hand)
    a = 60.0
    k, hist, p1, p2 = m.two_group_slab(c, a, 120)
    assert k == pytest.approx(m.two_group_k(c, (math.pi / a) ** 2), abs=5e-5)
    assert p1[60] > p1[0] and p2[60] > p2[0]
    # a uniform start is symmetric, so mode 3 sets the convergence, not mode 2
    k, hist, _, _ = m.two_group_slab(c, a, 60, tol=1e-12)
    k1, k2, k3 = (m.two_group_k(c, (n * math.pi / a) ** 2) for n in (1, 2, 3))
    rate = (hist[9] - k) / (hist[8] - k)
    assert rate == pytest.approx(k3 / k1, rel=0.01)
    assert k2 / k1 == pytest.approx(0.731, abs=1e-3)


def test_walk_first_flight_by_hand():
    # cut-off just below the source energy and a light nucleus: one collision
    # ends the history, so <r^2>/6 is that of one exponential flight, 2 l^2/6
    story = load(8, "story")
    n, l = 60000, 2.5
    nuc = [(1.0001, lambda e: np.full(np.shape(e), 1 / l))]
    E0 = np.full(n, 1.0)
    t, se = story._walk(np.random.default_rng(3), n, E0, nuc, 1 - 1e-9)
    assert abs(t - l * l / 3) < 4 * se
    # without the first flight the neutron has not moved at all
    assert story._walk(np.random.default_rng(3), n, E0, nuc, 1 - 1e-9, True)[0] == 0.0


def test_leak_mc_balance_and_infinite_medium():
    leak = load(8, "leak_mc")
    k, se, q, _, fate = leak.run(None, n=3000, gens=10, skip=2)
    assert fate["leak_fast"] == fate["leak_th"] == 0.0
    # above the cut-off every neutron is counted exactly once ...
    fast = sum(v for key, v in fate.items() if key not in ("leak_th", "abs_th"))
    assert fast + q == pytest.approx(1.0, abs=1e-9)
    # ... below it the roulette keeps the sum only on the average
    assert sum(fate.values()) == pytest.approx(1.0, abs=5e-3)
    assert abs(k - 1.702) < 5 * se + 0.01                            # 34 groups, finegroup.py
    k1, _, _, _, f1 = leak.run((46.2, 40.5, 60.0), n=3000, gens=10, skip=4)
    assert sum(f1.values()) == pytest.approx(1.0, abs=5e-3)
    assert f1["leak_fast"] > 10 * f1["leak_th"] and k1 < 0.7 * k


def test_wrong_fast_constants_hide_without_leakage():
    # scale every fast constant by the same factor: k-inf cannot see it, the
    # finite core can (the point of lesson h-weighting)
    c = dict(D1=1.4, D2=0.3, Sa1=0.005, Sa2=0.18, nuSf1=0.005, nuSf2=0.33, S12=0.024)
    bad = dict(c, Sa1=1.6 * c["Sa1"], nuSf1=1.6 * c["nuSf1"], S12=1.6 * c["S12"])
    assert m.two_group_k(bad) == pytest.approx(m.two_group_k(c))
    assert m.two_group_k(bad, 0.0116) / m.two_group_k(c, 0.0116) > 1.15


def test_example_numbers_by_hand():
    # WE 8-1, beryllium: a = 20 + 2.13 x 0.50, g = 2D/L coth(a/L)
    g = 2 * 0.5 / 21 / math.tanh(21.065 / 21)
    assert m.slab_albedo(0.5, 21.0, 21.065) == pytest.approx((1 - g) / (1 + g))
    assert round(m.slab_albedo(0.5, 21.0, 21.065), 3) == 0.882
    # WE 8-6: k = 1.702/((1 + 55.3 B2)(1 + 1.52 B2)) = 1 gives B2 = 0.01213
    assert 1.702 / ((1 + 55.3 * 0.01213) * (1 + 1.52 * 0.01213)) == pytest.approx(1.0, abs=1e-3)
    Bz2 = (math.pi / 67.46) ** 2
    assert 2.405 / math.sqrt(0.01213 - Bz2) - 3.73 == pytest.approx(20.4, abs=0.1)


def test_kernel_mean_of_a_gaussian_is_the_age_formula():
    # distances drawn from the age kernel (variance 2 tau per axis): the mean of
    # sin(Br)/(Br) must be exp(-B2 tau), the formula of the lesson
    bare = load(8, "bare_core")
    tau, B2 = 40.0, 0.012
    r = np.linalg.norm(np.random.default_rng(5).normal(scale=math.sqrt(2 * tau), size=(200000, 3)), axis=1)
    mean, se = bare.kernel_mean(r, B2)
    assert abs(mean - math.exp(-B2 * tau)) < 4 * se


def test_uranium_scattering_shortens_the_age_of_the_mixture():
    # 4 % of the volume, but U-238 scatters fast neutrons well: the age without
    # it is about 4 cm2 larger (59.6 against 55.3)
    leak = load(8, "leak_mc")
    with_u, se1, _, _ = leak.mixture_age(n=30000, seed=11)
    without, se2, _, _ = leak.mixture_age(n=30000, seed=12, with_u238=False)
    assert abs(with_u - 55.3) < 4 * se1
    assert without - with_u > 3 * math.hypot(se1, se2)


def test_exercise_marks_are_all_filled():
    ex = load(8, "exercises")
    assert ex.fill("a <x> b", x="1") == "a 1 b"
    with pytest.raises(ValueError):
        ex.fill("a <x> b <y>", x="1")
    with pytest.raises(ValueError):
        ex.fill("a <x>", x="1", z="2")
    assert ex.m(1.652e13, ".2e") == r"$1.65\times10^{13}$"
