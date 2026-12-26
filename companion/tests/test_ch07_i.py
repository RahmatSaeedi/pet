"""Chapter 7, lessons i (numerics): hand-checked tests of lib_i."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

li = load(7, "lib_i")
m = load(7, "model")


def test_face_coupling_by_hand():
    # equal cells: D/h; water D 0.16, h 5 -> 0.032
    assert li.face_coupling(0.16, 5.0, 0.16, 5.0) == pytest.approx(0.032)
    # water 1 cm | graphite 1 cm: 2*0.16*0.84/(0.16+0.84) = 0.2688
    assert li.face_coupling(0.16, 1.0, 0.84, 1.0) == pytest.approx(0.2688)


def test_boundary_coupling_by_hand():
    # Marshak, water, h = 5: 1/(5/0.32 + 2) = 1/17.625
    assert li.boundary_coupling(0.16, 5.0, 0.5) == pytest.approx(1 / 17.625)
    assert li.boundary_coupling(0.16, 5.0, None) == pytest.approx(0.064)
    assert li.boundary_coupling(0.16, 5.0, 0.0) == 0.0


def test_thomas_steps_three_cells():
    lo = [0.0, -0.032, -0.032]
    di = [0.1305, 0.1625, 0.0985 + 0.032 + 1 / 17.625]
    up = [-0.032, -0.032, 0.0]
    rhs = [5e6, 5e6, 5e6]
    cp, dp, x = li.thomas_steps(lo, di, up, rhs)
    assert cp[0] == pytest.approx(-0.032 / 0.1305)
    assert dp[0] == pytest.approx(5e6 / 0.1305)
    a = np.diag(di) + np.diag(up[:-1], 1) + np.diag(lo[1:], -1)
    assert np.allclose(a @ np.array(x), rhs)
    assert x[0] == pytest.approx(4.99524e7, rel=1e-5)


def test_eig2_and_power_steps():
    a = [[0.051706, -0.0112], [-0.0112, 0.074106]]
    f = [0.046475, 0.046475]
    k1, k2 = li.eig2_k(a, f)
    # F = f I: k = f / eigenvalue of A; trace and determinant by hand
    tr, det = 0.051706 + 0.074106, 0.051706 * 0.074106 - 0.0112 ** 2
    lam = (tr - math.sqrt(tr * tr - 4 * det)) / 2
    assert k1 == pytest.approx(0.046475 / lam)
    assert k2 < k1
    steps = li.power_steps2(a, f, [1.0, 1.0], 60)
    assert steps[-1][0] == pytest.approx(k1, rel=1e-10)
    assert steps[0][0] == pytest.approx(0.929256, rel=1e-4)


def test_wielandt_ratio_and_order():
    assert li.wielandt_ratio(1.0, 0.9, None) == pytest.approx(0.9)
    # shift to 1.1: (1 - 1/1.1)/(1/0.9 - 1/1.1)
    assert li.wielandt_ratio(1.0, 0.9, 1.1) == pytest.approx(
        (1 - 1 / 1.1) / (1 / 0.9 - 1 / 1.1))
    assert li.observed_order(4e-3, 1e-3) == pytest.approx(2.0)
    assert m.richardson(1.0006767, 1.0006644) == pytest.approx(
        1.0006644 - 0.0000123 / 3)
