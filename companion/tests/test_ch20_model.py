"""Chapter 20 model: hand-checked tests (pure functions only)."""
import math

import pytest

from homayoun.chapters import load

m = load(20, "model")


def test_hydraulic_diameter_wide_slot_tends_to_2g():
    # D_h = 4wg / 2(w+g) -> 2g when g << w; exact value by hand for 66.5 x 2.23
    assert m.slot_dh(66.5e-3, 2.23e-3) == pytest.approx(4 * 66.5 * 2.23 / (2 * 68.73) * 1e-3)
    assert m.slot_dh(1.0, 1e-4) == pytest.approx(2e-4, rel=1e-3)
    # a circle: 4 (pi r^2) / (2 pi r) = 2 r
    assert m.hydraulic_diameter(math.pi, 2 * math.pi) == pytest.approx(2.0)


def test_laminar_profile_mean_and_gradient():
    g, vm, mu = 2e-3, 0.1, 1e-3
    # numerical mean of the parabola equals vm; peak 1.5 vm
    n = 2000
    mean = sum(m.laminar_profile((i + 0.5) * g / n, g, vm) for i in range(n)) / n
    assert mean == pytest.approx(vm, rel=1e-6)
    assert m.laminar_profile(g / 2, g, vm) == pytest.approx(1.5 * vm)
    # f = 96/Re follows from 12 mu v / g^2 with D_h = 2g
    rho = 1000.0
    dpdx = m.laminar_dpdx(mu, vm, g)
    f = dpdx * 2 * g / (0.5 * rho * vm ** 2)
    assert f == pytest.approx(m.f_laminar_plates(m.reynolds(rho, vm, 2 * g, mu)))


def test_shah_london_limits():
    assert m.fre_rect(1e-9) == pytest.approx(96.0, rel=1e-6)
    assert m.fre_rect(1.0) == pytest.approx(56.9, rel=0.002)   # square duct 56.91


def test_colebrook_fixed_point_and_blasius():
    f, it, _ = m.f_colebrook(1e5, 0.0)
    # smooth pipe at Re 1e5: Colebrook 0.0180; Blasius 0.0178
    assert f == pytest.approx(0.0180, abs=2e-4)
    assert m.f_blasius(1e5) == pytest.approx(0.3164 / 10 ** 1.25, rel=1e-9)
    x = 1 / math.sqrt(f)
    assert m.colebrook_rhs(f, 1e5, 0.0) == pytest.approx(x, rel=1e-10)
    assert it < 20


def test_laminar_equivalent_and_transition():
    assert m.laminar_equivalent_factor(1e-9) == pytest.approx(2 / 3, rel=1e-6)
    a = 0.0335
    # continuous at both ends of the PLTEMP bridge
    assert m.f_channel(2200.0, a) == pytest.approx(m.fre_rect(a) / 2200.0)
    assert m.f_channel(2999.999, a) == pytest.approx(m.f_blasius(3000.0), rel=1e-5)


def test_loss_coefficients():
    assert m.k_expansion(0.25) == pytest.approx(0.5625)
    assert m.k_expansion(1.0) == 0.0
    assert m.k_contraction_cc(0.62) == pytest.approx((1 / 0.62 - 1) ** 2)
    assert m.k_refer(1.0, 1.0, 2.0) == pytest.approx(4.0)
    assert m.cc_weisbach(1.0) == pytest.approx(1.0)
    assert m.k_contraction(1.0) == pytest.approx(0.0)


def test_power_law_split():
    q, dp = m.split_power_law([1.0, 4.0], 3.0, 2.0)
    # R^-1/2: 1 and 0.5 -> flows 2 and 1, dp = 1 * 2^2 = 4 = 4 * 1^2
    assert q == pytest.approx([2.0, 1.0])
    assert dp == pytest.approx(4.0)
    q, dp = m.split_power_law([1.0, 2.0], 3.0, 1.0)   # resistors: 2 and 1
    assert q == pytest.approx([2.0, 1.0])
    assert m.gap_exponent(0.25) == pytest.approx(5 / 7)
    assert m.gap_exponent(1.0) == pytest.approx(2.0)   # laminar: v ~ g^2


def test_channel_inversion_and_network():
    rho, mu = 993.0, 6.8e-4
    c = m.Channel("c", 66.5e-3, 2.23e-3, 0.6, n=1, k_in=0.5, k_out=0.3)
    v = 3.0
    dp = c.dp(v, rho, mu)
    assert c.velocity(dp, rho, mu) == pytest.approx(v, rel=1e-9)
    p1 = m.Path("a", [c], a_fit=1.0, k_fit=0.0, n=2)
    p2 = m.Path("b", [m.Channel("d", 66.5e-3, 2.0e-3, 0.6)], n=1)
    q = 3 * c.area * 3.0
    dpn, flows, _ = m.solve_network([p1, p2], q, rho, mu)
    assert sum(flows) == pytest.approx(q, rel=1e-8)
    # the narrower, loss-free channel and the wider channel share one dp
    assert p2.flow(dpn, rho, mu) == pytest.approx(flows[1], rel=1e-8)


def test_slot_leak_matches_laminar_channel():
    rho, mu = 993.0, 6.8e-4
    w, g, L, dp = 0.08, 2e-4, 0.6, 100.0
    q = m.slot_laminar_flow(dp, w, g, L, mu)
    v = q / (w * g)
    # parallel-plate law gives back dp
    assert m.laminar_dpdx(mu, v, g) * L == pytest.approx(dp)


def test_plate_mechanics_by_hand():
    e, t, nu = 70e9, 1e-3, 0.3
    d = m.flexural_rigidity(e, t, nu)
    assert d == pytest.approx(70e9 * 1e-9 / (12 * 0.91))
    q, b = 1000.0, 0.06
    # mean of w(x) over the span = q b^4 / 720 D
    n = 4000
    mean = sum(m.clamped_deflection((i + 0.5) * b / n, q, b, d) for i in range(n)) / n
    assert mean == pytest.approx(m.clamped_wmean(q, b, d), rel=1e-6)
    assert m.clamped_deflection(b / 2, q, b, d) == pytest.approx(m.clamped_wmax(q, b, d))


def test_miller_formula_scaling():
    v1 = m.miller_velocity(70e9, 1e-3, 2e-3, 0.06, 1000.0, 0.3)
    v2 = m.miller_velocity(70e9, 2e-3, 2e-3, 0.06, 1000.0, 0.3)
    assert v2 / v1 == pytest.approx(2 ** 1.5)
    v3 = m.miller_velocity(70e9, 1e-3, 2e-3, 0.12, 1000.0, 0.3)
    assert v3 / v1 == pytest.approx(0.25)
    assert v1 ** 2 == pytest.approx(15 * 70e9 * 1e-9 * 2e-3 / (1000 * 0.06 ** 4 * 0.91))


def test_beam_root_and_frequency():
    assert m.beam_root(1) == pytest.approx(m.BETA1_CLAMPED, rel=1e-9)
    assert m.beam_root(2) == pytest.approx(7.853204624, rel=1e-8)
    # oscillator gain: 1 at r -> 0, 1/(2 zeta) at r = 1
    assert m.oscillator_gain(0.0, 0.05) == pytest.approx(1.0)
    assert m.oscillator_gain(1.0, 0.05) == pytest.approx(10.0)


def test_pump_operating_point():
    h0, q0, a, r = 1.0e5, 0.3, 0.5, 5.0e5
    q = m.operating_point(h0, q0, a, r)
    assert m.pump_head(q, h0, q0, a) == pytest.approx(r * q * q)


def test_hand_chain_of_one_standard_element():
    # lesson chain: seven terms with the printed inputs, Pa
    rho, mu, dh = 991.31, 6.2611e-4, m.slot_dh(66.5e-3, 2.23e-3)
    box, ch, noz = (m.dyn(rho, v) for v in (1.9854, 3.0641, 3.2031))
    f = m.f_blasius(m.reynolds(rho, 3.0641, dh, mu))
    total = (0.343 * box + (0.1389 + f * 0.625 / dh + 0.1272) * ch
             + (0.1541 + 0.0241 + 1.0) * noz)
    assert total == pytest.approx(25628, rel=1e-3)


def test_narrow_channel_iteration_and_exponents():
    # the puzzle: 0.10 mm narrower, same channel pressure drop
    rho, mu = 991.31, 6.2611e-4

    def speed(g):
        dh, v = m.slot_dh(66.5e-3, g), 3.0
        for _ in range(40):
            f = m.f_blasius(m.reynolds(rho, v, dh, mu))
            v = math.sqrt(2 * 18967 / rho / (0.2661 + 0.625 * f / dh))
        return v

    ratio = speed(2.13e-3) / speed(2.23e-3)
    assert ratio == pytest.approx(0.971, abs=5e-4)
    assert ratio * 2.13 / 2.23 == pytest.approx(0.927, abs=5e-4)
    assert m.gap_exponent(0.25) == pytest.approx(5 / 7)
    assert (2.13 / 2.23) ** (12 / 7) == pytest.approx(0.924, abs=5e-4)


def test_edge_stress_and_offcentre_gap():
    # sigma = (q/2)(w/a)^2 from the curvature of the clamped shape at x = 0
    q, w, a = 1000.0, 66.5e-3, 1.27e-3
    d, h = m.flexural_rigidity(68.9e9, a, 0.33), 1e-6
    y = [m.clamped_deflection(i * h, q, w, d) for i in range(3)]
    curvature = (y[2] - 2 * y[1] + y[0]) / h ** 2
    assert 6 * d * curvature / a ** 2 == pytest.approx(q / 2 * (w / a) ** 2, rel=1e-3)
    # mean cube of a gap c(1 + e cos t) is 1 + 1.5 e^2
    n = 720
    for e in (0.5, 1.0):
        mean = sum((1 + e * math.cos(2 * math.pi * i / n)) ** 3 for i in range(n)) / n
        assert mean == pytest.approx(1 + 1.5 * e * e)


def test_laminar_entrance_of_a_wide_channel():
    # 0.011 Re D_h between plates (a round tube needs 0.056 Re D_h)
    dh = m.slot_dh(66.5e-3, 2.23e-3)
    assert m.entrance_length_laminar(2000.0, dh) == pytest.approx(0.095, abs=1e-3)
    assert m.entrance_length_laminar(326.0, dh) == pytest.approx(0.0155, abs=2e-4)


def test_added_mass_of_a_closed_channel():
    # independent of the model's series: a channel closed at both sides and
    # open at the two ends; the numbers are worked by hand in the lesson
    rho, g, w = 991.31, 2.23e-3, 66.5e-3
    share = m.shape_numbers()[0] ** 2
    assert share == pytest.approx(0.690, abs=1e-3)
    long = m.added_mass_long(rho, 0.625, g)
    assert long == pytest.approx(0.690 * 991.31 * 0.625 ** 2 / (math.pi ** 2 * g), rel=2e-3)
    # cross-flow adds only a little while the half-wave is longer than the width
    assert 1.0 < m.added_mass_slot(rho, 0.625, g, w) / long < 1.005
    # quadratic in the half-wave, inverse in the gap
    assert m.added_mass_long(rho, 0.3125, g) == pytest.approx(long / 4)
    assert m.added_mass_long(rho, 0.625, g / 2) == pytest.approx(2 * long)


def test_plate_in_water_has_a_series_of_frequencies():
    d, mp = 13.1984, 5.1671
    args = (d, mp, 66.5e-3, 0.625, 2.23e-3, 991.31)
    f = [m.wet_frequency(*args, n, channels=1.0) for n in range(1, 16)]
    assert all(b > a for a, b in zip(f, f[1:]))
    assert f[0] == pytest.approx(27, abs=1)
    assert f[0] < 0.2 * 3.0641 / 1.27e-3 < f[-1]      # shedding lies inside
    assert m.wet_frequency(*args, 1, channels=0.0) == pytest.approx(1287, rel=5e-3)


def test_contraction_fit_follows_weisbach():
    # Weisbach 1875, par. 438: area ratio 0.1 ... 1.0
    table = [0.624, 0.632, 0.643, 0.659, 0.681, 0.712, 0.755, 0.813, 0.892, 1.0]
    for i, cc in enumerate(table, 1):
        assert 0.63 + 0.37 * (i / 10) ** 3 == pytest.approx(cc, abs=0.008)
