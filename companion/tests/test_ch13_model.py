"""Chapter 13 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(13, "model")

# a simple one-group kinetics set for hand checks
K1 = m.make_kin([0.0065], [0.08], 1.0e-4)


def test_inhour_one_group_by_hand():
    # one group: rho = w Lam + beta w/(w + lam); check the root satisfies it
    rho = 1.0e-4
    roots = m.inhour_roots(rho, K1)
    w = max(roots)
    assert float(m.rho_inhour(w, K1)) == pytest.approx(rho, rel=1e-9)
    # small reactivity: w ~ rho/(Lam + beta/lam)
    assert w == pytest.approx(rho / (1e-4 + 0.0065 / 0.08), rel=0.02)


def test_exact_step_starts_at_one():
    n = m.step_response_exact(0.002, K1, [0.0])[0]
    assert n == pytest.approx(1.0, rel=1e-9)


def test_zero_power_transfer_limits():
    # low frequency: integrator 1/(s sum beta/lam); plateau 1/beta; high 1/(s Lam)
    s_lo, s_hi = 1e-6j, 1e6j
    g_lo = m.G0(s_lo, K1)
    assert abs(g_lo) == pytest.approx(1.0 / (1e-6 * (1e-4 + 0.0065 / 0.08)),
                                      rel=1e-4)
    assert abs(m.G0(s_hi, K1)) == pytest.approx(1.0 / (1e6 * 1e-4), rel=1e-3)
    plateau = abs(m.G0(1j * math.sqrt(0.08 * 0.0065 / 1e-4), K1))
    assert plateau == pytest.approx(1.0 / 0.0065, rel=0.05)
    # one-group helper equals G0 for one family
    s = 0.3 + 2.0j
    assert m.G0_one_group(s, 0.0065, 0.08, 1e-4) == pytest.approx(m.G0(s, K1))


def test_nordheim_fuchs_closed_form():
    nf = m.nordheim_fuchs(100.0, 5e-5, 1e-9)
    assert nf["E_tot"] == pytest.approx(2 * 100 * 5e-5 / 1e-9)
    assert nf["P_max"] == pytest.approx(100 ** 2 * 5e-5 / 2e-9)
    assert nf["E_peak"] == pytest.approx(nf["E_tot"] / 2)
    assert nf["fwhm"] == pytest.approx(3.5255 / 100, rel=1e-4)
    # shape: half maximum at t_m +- fwhm/2
    half = m.nf_shape(nf["fwhm"] / 2, 100.0, 1.0, 0.0)
    assert half == pytest.approx(0.5, rel=1e-9)


def test_steady_temperatures_and_defect():
    th = m.Thermal(Cf=1e4, Cc=2e4, hA=1e5, Wcp=1e5, Tin=30.0, fd=0.0)
    Tf, Tc = m.steady_temps(1e6, th)
    assert Tc == pytest.approx(30.0 + 1e6 / 2e5)      # mean of in and out
    assert Tf == pytest.approx(Tc + 10.0)              # P/hA
    fb = m.Feedback(-1e-5, -2e-5)
    assert m.power_defect(1e6, th, fb) == pytest.approx(-1e-5 * 15 - 2e-5 * 5)


def test_linear_matrix_matches_rhs_jacobian():
    th = m.Thermal(Cf=6e4, Cc=2e5, hA=7e5, Wcp=1.15e6, Tin=38.0, fd=0.045)
    fb = m.Feedback(-2.6e-5, -2.0e-4)
    k = m.make_kin([2.8e-4, 1.5e-3, 1.4e-3, 3.0e-3, 9.5e-4, 2.0e-4],
                   [0.0127, 0.0317, 0.117, 0.312, 1.40, 3.85], 4.4e-5)
    P0 = 1e7
    f = m.rhs_function(k, th, fb, P0)
    y0 = m.initial_state(k, th, P0)
    J = m.numerical_jacobian(f, 0.0, y0, eps=1e-8)[:9, :9]
    A = m.linear_matrix(k, th, fb, P0)
    # the state of A uses c_i normalised by n0 = 1 exactly as y does
    assert np.allclose(J, A, rtol=1e-4, atol=1e-6 * np.abs(A).max())


def test_euler_methods_on_a_decay():
    f = lambda t, y: -2.0 * y               # noqa: E731
    y_e = m.explicit_euler(f, [1.0], 1.0, 0.01)[0]
    assert y_e == pytest.approx(0.98 ** 100, rel=1e-12)
    y_i, it = m.implicit_euler(f, [1.0], 1.0, 0.01)
    assert y_i[0] == pytest.approx(1.02 ** -100, rel=1e-9)
    # explicit Euler unstable above h = 2/2 = 1
    assert not np.isfinite(m.explicit_euler(f, [1.0], 400.0, 1.5)[0])


def test_bare_separation_by_hand():
    d = m.bare_separation(100.0, 300.0, 50.0, 1.2)
    B0 = (2.404825557695773 / 100) ** 2 + (math.pi / 300) ** 2
    Bax = (2.404825557695773 / 100) ** 2 + (2 * math.pi / 300) ** 2
    assert d["B0"] == pytest.approx(B0)
    assert d["d_ax"] == pytest.approx(50.0 * (Bax - B0) / 1.2)


def test_xenon_equilibrium_limits():
    e = m.xenon_equilibrium(1e20, 3e-18, 2.9e-5, 2.1e-5, 0.064, 0.002, 2.43)
    assert e["rho"] == pytest.approx(0.066 / 2.43, rel=1e-6)
    e0 = m.xenon_equilibrium(1.0, 3e-18, 2.9e-5, 2.1e-5, 0.064, 0.002, 2.43)
    assert e0["rho"] < 1e-10


def test_power_law_fit_exact():
    x = np.array([1.0, 2.0, 5.0, 10.0])
    c, n = m.power_law_fit(x, 0.5 * x ** 1.7)
    assert c == pytest.approx(0.5) and n == pytest.approx(1.7)


def test_coupled_solver_matches_ch12_reference_at_zero_power():
    # D-905: the coupled solver's neutron block is Ch 12's reference matrix;
    # with feedback off it must reproduce ch12 model.solve.
    pk = m.reference_kinetics()
    k = pk.make_set("test", [2.1e-4, 1.4e-3, 1.3e-3, 2.6e-3, 8.0e-4, 1.7e-4],
                    [0.0124, 0.0305, 0.111, 0.301, 1.14, 3.01], 5.0e-5)
    th = m.Thermal(Cf=6e4, Cc=2e5, hA=7e5, Wcp=1.15e6, fd=0.045, Tin=38.0)
    rho = 0.3 * k.beta
    sim = m.simulate(k, th, m.Feedback(0.0, 0.0), 1.0, 5.0,
                     rho_ext=m.step(rho), rtol=1e-10, atol=1e-14)
    ref = pk.solve(pk.step(rho), k, 5.0, rtol=1e-10, atol=1e-14)
    assert sim.P[-1] == pytest.approx(ref.n[-1], rel=1e-7)
    assert sim.P[-1] == pytest.approx(pk.step_exact(rho, k, [5.0])[0], rel=1e-7)


def test_slow_ramp_lag_is_not_the_step_time_constant():
    # k-final: behind the quasi-static line by beta/(lambda a n), which is
    # 1/lambda less than the step time constant (beta + a n)/(lambda a n).
    k = m.make_kin([0.0065 / 6] * 6, [0.08] * 6, 1.0e-4)   # one group, six parts
    th = m.Thermal(Cf=6e4, Cc=2e5, hA=7e5, Wcp=1.15e6, fd=0.045, Tin=38.0)
    fb, P0, r = m.Feedback(-2.6e-5, -2.0e-4), 1.0e7, 2.0e-7
    a = -m.power_defect(P0, th, fb)
    sim = m.simulate(k, th, fb, P0, 800.0, rho_ext=m.ramp(r), rtol=1e-9,
                     atol=1e-12, max_step=1.0)
    n = sim.at("P", 800.0) / P0
    lag = 800.0 - (n - 1.0) * a / r
    assert lag == pytest.approx(k.beta / (0.08 * a * n), rel=0.03)
    assert abs(lag - (k.beta + a * n) / (0.08 * a * n)) > 10.0


def test_time_constant_is_not_the_time_of_arrival():
    # 0.10 $ at 10 MW: after one minute 28 % of the rise is still missing,
    # after five minutes less than 2 % (numbers printed in the lesson).
    c = load(13, "common")
    k, th, fb = c.kin(), c.thermal(), c.feedback()
    rho = 0.10 * k.beta
    Pf = 10.0 + rho / abs(m.power_defect(1e7, th, fb)) * 10.0
    sim = m.simulate(k, th, fb, 1e7, 300.0, rho_ext=m.step(rho), rtol=1e-9,
                     atol=1e-12, max_step=1.0)
    missing = [(Pf - sim.at("P", t) / 1e6) / (Pf - 10.0) for t in (60.0, 120.0, 300.0)]
    assert Pf == pytest.approx(15.44, abs=0.01)
    assert missing == pytest.approx([0.278, 0.129, 0.017], abs=0.002)


def test_energy_over_peak_power_does_not_depend_on_gamma():
    # s0 E_m / P_max = 2 for every feedback proportional to the energy; E_m is
    # half of the total. ANL's 1.65 cannot be reached by changing gamma.
    for gam in (2e-10, 4e-10, 9e-10):
        nf = m.nordheim_fuchs(83.2, 43.74e-6, gam)
        assert 83.2 * 0.5 * nf["E_tot"] / nf["P_max"] == pytest.approx(2.0, rel=1e-9)


def test_small_late_feedback_is_sufficient_for_the_published_peak():
    late = load(13, "l_late").with_late_feedback(110.0, 0.04)
    assert late["P"] == pytest.approx(287.0, abs=2.0)
    assert late["E"] == pytest.approx(5.5, abs=0.1)
    assert late["extra"] < 0.15                       # dollars


def test_numbers_taken_from_chapters_11_and_14_are_still_the_printed_ones():
    # Read by name. If this fails, the other chapter has changed: correct
    # c-origins (trap water; xenon and samarium in warmer water), i-history
    # (worth of xenon) and u-homayoun (tellurium capsule).
    two = load(13, "l_secondway").solve()
    assert two["ch11"] == pytest.approx(189.0, abs=1.0)
    assert two["d_trap"] == pytest.approx((247.0, 21.0), abs=0.6)
    assert abs(two["ch11"] - two["d_trap"][0]) < 3.5 * two["d_trap"][1]
    net, absorb = load(13, "l_target").solve()[-2:]
    assert (net, absorb) == pytest.approx((0.28, 1.08), abs=0.005)
    parts = {r["name"]: r for r in load(13, "l_absorbers").solve()}
    assert parts["Xe-135"]["worth"] == pytest.approx(-0.032, abs=0.0005)
    assert parts["Xe-135"]["part"] * 1e5 == pytest.approx(-2.7, abs=0.1)
    assert parts["Sm-149"]["part"] * 1e5 == pytest.approx(-1.6, abs=0.1)
