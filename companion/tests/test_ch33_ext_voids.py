"""Chapter 33 extra lesson g4 (void channels): hand-checked values."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(33, "model")
V = load(33, "model_voids")
MU = 0.14911555388383166          # concrete 1 MeV, narrow beam (l_narrow)


def test_mu_is_the_book_value():
    assert float(m.make_medium("concrete").mu(1.0)) == pytest.approx(MU)


def test_channel_mean_by_hand():
    # t = 60 cm, f = 1e-3: exp(-8.9469) = 1.3014e-4; 0.999 * that + 1e-3
    assert math.exp(-MU * 60) == pytest.approx(1.3014e-4, rel=1e-3)
    assert V.mean_t_channel(MU, 60.0, 1e-3) == pytest.approx(1.1300e-3, rel=1e-3)


def test_crossover_thickness():
    # ln(999)/0.149116 = 46.31 cm; at that thickness the two terms are equal
    tc = V.crossover_t(MU, 1e-3)
    assert tc == pytest.approx(46.32, abs=0.02)
    assert (1 - 1e-3) * math.exp(-MU * tc) == pytest.approx(1e-3, rel=1e-9)


def test_homogenised_wall_is_not_the_channel():
    # exp(-(1-f) mu t) for f = 1e-2, t = 60: 1.42e-4, against 1.013e-2
    assert math.exp(-0.99 * MU * 60) == pytest.approx(1.423e-4, rel=2e-3)
    assert V.mean_t_channel(MU, 60.0, 1e-2) / math.exp(-0.99 * MU * 60) > 70


def _brute(mu, t, w, pitch, theta, n=40001):
    """Straight-ray average over the entry offset, void length by overlap."""
    v0 = np.linspace(-0.5 * pitch - t * math.tan(theta) - w,
                     0.5 * pitch + t * math.tan(theta) + w, n)
    tn = math.tan(theta)
    u = np.linspace(0.0, t, 801)
    tot = np.zeros(n)
    for k in range(0, n, 20000):
        v = v0[k:k + 20000, None] + u[None, :] * tn
        inside = (np.abs(v) < 0.5 * w).mean(axis=1) * t
        tot[k:k + 20000] = np.exp(-mu * (t - inside) / math.cos(theta))
    span = v0[-1] - v0[0]
    solid = math.exp(-mu * t / math.cos(theta))
    return (float(np.trapezoid(tot, v0)) + (pitch - span) * solid) / pitch


@pytest.mark.parametrize("deg", [0.5, 5.0, 30.0])
def test_trapezoid_formula_against_brute_force(deg):
    th = math.radians(deg)
    a = V.slit_mean_t(MU, 40.0, 1.0, 100.0, th)["mean"]
    b = _brute(MU, 40.0, 1.0, 100.0, th)
    assert a == pytest.approx(b, rel=3e-3)


def test_cutoff_angle_and_open_fraction():
    s = {"t": 40.0, "w": 1.0, "pitch": 100.0}
    assert math.degrees(math.atan(1.0 / 40.0)) == pytest.approx(1.432, abs=1e-3)
    r = V.slit_mean_t(MU, 40.0, 1.0, 100.0, math.radians(1.0))
    assert r["open"] == pytest.approx((1.0 - 40.0 * math.tan(math.radians(1))) / 100.0)
    assert V.slit_mean_t(MU, 40.0, 1.0, 100.0, math.radians(3.0))["open"] == 0.0
    assert s["w"] / s["pitch"] == 0.01


def test_slit_at_zero_angle_equals_channel():
    assert V.slit_mean_t(MU, 40.0, 1.0, 100.0, 0.0)["mean"] == pytest.approx(
        V.mean_t_channel(MU, 40.0, 0.01))


def test_mc_void_channel_small_run():
    med = m.make_medium("concrete")
    r = V.slit_mc(med, 1.0, 80.0, 0.1, 100.0, 0.0, 200000, seed=5)
    # the slit-born part is the open fraction (sampling noise a few percent
    # at this size); the whole is at least the analytic uncollided value
    assert r["mean_void"] == pytest.approx(1e-3, rel=0.25)
    assert r["mean"] > 0.9 * V.mean_t_channel(MU, 80.0, 1e-3)
