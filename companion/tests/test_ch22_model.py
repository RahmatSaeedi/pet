"""Chapter 22 model tests (hand-checked values; pure functions, plus the
register-built core constants checked against Chapter 13's printed values)."""
import math

import numpy as np

from homayoun.chapters import load

m = load(22, "model")


def test_daughter_of_decay_modes():
    assert m.daughter_za(55138, 1.0) == (56138, True)        # beta-
    assert m.daughter_za(35087, 1.5) == (36086, True)        # beta- then n
    assert m.daughter_za(56137, 3.0) == (56137, True)        # IT
    assert m.daughter_za(94239, 4.0) == (92235, True)        # alpha
    assert m.daughter_za(98252, 6.0)[1] is False             # SF leaves


def test_way_wigner_integrated_form_and_energy():
    t, T = 3600.0, 40.14 * 86400
    r = float(m.way_wigner_ratio(t, T))
    assert abs(r - 0.0622 * (3600 ** -0.2 - (3600 + T) ** -0.2)) < 1e-15
    assert abs(r - 0.00903) < 5e-6                           # lesson c-waywigner
    # energy = integral of the ratio (numerical check)
    s = np.logspace(-6, math.log10(t), 20000)
    num = np.trapezoid(m.way_wigner_ratio(s, T), s)
    assert abs(num - float(m.way_wigner_energy(t, T))) / num < 2e-3


def test_one_segment_history_equals_closed_form():
    lam = np.array([1e-1, 1e-3, 1e-6])
    a = np.array([0.3, 0.01, 1e-6])
    t = np.array([0.0, 10.0, 1e4])
    T = 5e5
    x = m.exp_history(t, [(T, 1.0)], a, lam, 200.0)
    y = m.exp_history_ratio(t, T, a, lam, 200.0)
    assert np.allclose(x, y, rtol=1e-12)
    # two back-to-back segments = one long segment
    z = m.exp_history(t, [(T / 2, 1.0), (T / 2, 1.0)], a, lam, 200.0)
    assert np.allclose(z, y, rtol=1e-12)


def test_u239_np239_equilibrium_and_bateman():
    R, l1, l2, E1, E2, Q = 0.1276, math.log(2) / 1407.0, math.log(2) / 203558.4, 0.46, 0.40, 201.34
    p1, p2 = m.u239_np239_power([0.0], 1e12, R, l1, l2, E1, E2, Q)
    assert abs(p1[0] - R * E1 / Q) < 1e-12 and abs(p2[0] - R * E2 / Q) < 1e-12
    # after a long time only Np-239 remains, decaying with lam2
    q1 = m.u239_np239_power([3e5], 1e12, R, l1, l2, E1, E2, Q)[1][0]
    q2 = m.u239_np239_power([4e5], 1e12, R, l1, l2, E1, E2, Q)[1][0]
    assert abs(q2 / q1 - math.exp(-l2 * 1e5)) < 1e-6


def test_coastdown_and_flywheel_tau():
    assert abs(float(m.coastdown_hyperbolic(14.777, 14.777)) - 0.5) < 1e-12
    tau = m.flywheel_tau(52.0, 1480 * 2 * math.pi / 60, 84.53e3)
    assert abs(tau - 14.777) < 0.01                          # l_pump_a
    assert abs(m.coasted_volume(10.0, 10.0, "hyp") - 10 * math.log(2)) < 1e-12


def test_laminar_friction_limits():
    assert abs(m.f_laminar_rect(1000.0, 0.0) - 0.096) < 1e-12   # parallel plates, Darcy 96/Re
    assert abs(m.f_laminar_rect(1.0, 1.0) - 96 * 0.5929) < 1e-9  # square duct
    assert abs(m.f_blasius(1e4) - 0.0316) < 1e-6


def test_nc_scaling_laws():
    W1 = m.nc_flow_turbulent(1e4, 4e-4, 992.0, 4179.0, 3.0, 1e6)
    W2 = m.nc_flow_turbulent(8e4, 4e-4, 992.0, 4179.0, 3.0, 1e6)
    assert abs(W2 / W1 - 2.0) < 1e-12                        # P x 8 -> W x 2
    L1 = m.nc_flow_laminar(1e4, 4e-4, 992.0, 4179.0, 3.0, 1e3)
    L2 = m.nc_flow_laminar(4e4, 4e-4, 992.0, 4179.0, 3.0, 1e3)
    assert abs(L2 / L1 - 2.0) < 1e-12                        # P x 4 -> W x 2


def test_core_constants_match_chapter13():
    c = load(22, "common")
    th = c.Core().thermal()
    assert abs(th["Cf"] / 1e3 - 60.17) < 0.01
    assert abs(th["Cc"] / 1e3 - 203.1) < 0.1
    assert abs(th["hA"] / 1e3 - 719.3) < 0.1
    assert abs(th["h"] - 18485) < 1.0
