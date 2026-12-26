"""Chapter 7, group j (transport reference): hand-checked tests."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

j = load(7, "lib_j")
sn = load(7, "sn")


def test_two_point_gauss_exact_to_cubic():
    x, w = j.gauss_two_point()
    for p in range(4):
        assert j.rule_error(x, w, p) == pytest.approx(0.0, abs=1e-14)
    # mu^4: 2/9 instead of 2/5
    assert j.rule_error(x, w, 4) == pytest.approx(2 / 9 - 2 / 5)


def test_double_gauss_s2_is_two_stream():
    mu, w = sn.quadrature(2, double=True)
    assert mu[0] == pytest.approx(0.5) and w[0] == pytest.approx(1.0)
    mu, w = sn.quadrature(2, double=False)
    assert mu[0] == pytest.approx(1 / math.sqrt(3)) and w[0] == pytest.approx(1.0)


def test_s2_milne_by_hand():
    assert j.s2_milne(0.5) == 0.5
    assert j.s2_milne(1 / math.sqrt(3)) == pytest.approx(0.57735, rel=1e-5)


def test_diffusion_half_thickness_by_hand():
    # c = 1.3: B = sqrt(0.9) = 0.948683; pi/(2B) = 1.655760; minus 0.710446
    assert j.diffusion_half_thickness(1.3) == pytest.approx(0.945314, rel=1e-5)


def test_source_iteration_infinite_medium_limit():
    # thick slab, reflecting centre: centre flux -> S/(1 - c) = 2 for c = 0.5
    sl = sn.Slab([(20.0, 40, {"st": 1.0, "ss": 0.5, "s": 1.0})], 4)
    phi, it = sl.source_iteration("reflect", tol=1e-8)
    assert phi[0] == pytest.approx(2.0, rel=1e-6)
    assert it < 40
    assert np.allclose(phi, sl.fixed_source("reflect"), rtol=1e-6)


def test_transport_buckling_limits():
    # small c - 1: c arctan(B)/B = 1 -> B^2 ~ 3 (c - 1)/c
    b = j.transport_buckling(1.001)
    assert b * b == pytest.approx(3 * 0.001 / 1.001, rel=2e-3)
    # c = 1.3 by hand: arctan(1.0571)/1.0571 = 0.76923
    assert j.transport_buckling(1.3) == pytest.approx(1.0571, rel=1e-4)


def test_transport_kappa():
    # c = 0.5: kappa = tanh(2 kappa) -> 0.95750 (classical one-speed value)
    k = j.transport_kappa(0.5)
    assert k == pytest.approx(math.tanh(2 * k), abs=1e-12)
    assert k == pytest.approx(0.9575, abs=1e-4)
    # weak absorption: kappa^2 -> 3 (1 - c)
    assert j.transport_kappa(0.9999) ** 2 == pytest.approx(3e-4, rel=1e-3)
    # almost pure absorber: kappa -> 1 (relaxation length = mean free path)
    assert j.transport_kappa(0.002) == 1.0


def test_hand_sweep():
    """lesson_j_sweep: the first sweep by hand, and the limit against the
    S_N program of the chapter."""
    s = load(7, "lesson_j_sweep")
    tau, rows, unit, limit, leak, absorbed = s.solve()
    e = math.exp(-1.0)
    assert tau == 1.0
    assert rows[0][2] == pytest.approx(0.5 * (1 - e))
    assert rows[0][3] == pytest.approx(0.5 * (1 - e) * (1 + e))
    assert limit == pytest.approx(unit / (1 - 0.5 * unit))
    assert leak + absorbed == pytest.approx(1.0)
