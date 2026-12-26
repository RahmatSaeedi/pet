"""Chapter 30 half-life lessons: hand-checked values of lib_f."""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from homayoun.chapters import load  # noqa: E402
f = load(30, "lib_f")
m = load(30, "model")


def test_interval_counts_exact_midpoint_scaling():
    lam = math.log(2) / 4062.6
    delta, n, r0 = 600.0, 18, 20.0
    mu = f.interval_counts(r0, lam, delta, n)
    tm = f.midpoints(delta, n)
    x = lam * delta / 2.0
    expect = r0 * delta * math.sinh(x) / x * np.exp(-lam * tm)
    assert np.allclose(mu, expect, rtol=1e-12)
    # ln N is exactly linear in t_mid with slope -lam
    slope = np.polyfit(tm, np.log(mu), 1)[0]
    assert slope == pytest.approx(-lam, rel=1e-10)


def test_wls_hand_example():
    t = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    n = np.array([4012.0, 2790.0, 2010.0, 1385.0, 1004.0])
    th, uth, lam, ulam, chi2, dof, res = f.fit_half_life(t, n)
    assert lam == pytest.approx(0.34833, abs=1e-4)
    assert ulam == pytest.approx(0.00719, abs=2e-5)
    assert th == pytest.approx(1.990, abs=2e-3)
    assert dof == 3


def test_wls_two_points_exact():
    t = np.array([0.0, 1.0])
    n = np.array([1000.0, 500.0])
    th, uth, lam, ulam, chi2, dof, res = f.fit_half_life(t, n)
    assert th == pytest.approx(1.0, rel=1e-9)
    assert chi2 == pytest.approx(0.0, abs=1e-12)


def test_wls_recovers_halflife_and_error_scale():
    lam = math.log(2) / 4062.6
    tm = f.midpoints(600.0, 18)
    rng = np.random.default_rng(7)
    ths, us, chis = [], [], []
    mu = f.interval_counts(20.0, lam, 600.0, 18)
    for _ in range(1500):
        th, u, *_r = f.fit_half_life(tm, rng.poisson(mu).astype(float))
        ths.append(th)
        us.append(u)
        chis.append(_r[3])
    assert np.mean(ths) == pytest.approx(4062.6, rel=0.005)
    assert np.std(ths, ddof=1) == pytest.approx(np.mean(us), rel=0.08)
    assert np.mean(chis) == pytest.approx(16.0, rel=0.08)


def test_dead_time_lengthens_apparent_half_life():
    lam = math.log(2) / 4062.6
    tm = f.midpoints(600.0, 18)
    mm = f.counts_dead_time(2.5e4, lam, 600.0, 18, 8e-6)
    th = f.fit_half_life(tm, mm)[0]
    assert th > 4062.6 * 1.05
    low = f.counts_dead_time(1.0, lam, 600.0, 18, 8e-6)
    assert f.fit_half_life(tm, low)[0] == pytest.approx(4062.6, rel=1e-3)


def test_impurity_gives_bowl_residuals():
    lam = math.log(2) / 4062.6
    tm = f.midpoints(600.0, 18)
    mu = f.interval_counts(2000.0, lam, 600.0, 18, 20.0)
    res = f.fit_half_life(tm, mu)[-1]
    assert res[0] > 0 and res[-1] > 0 and res[8] < 0
    assert m.runs(res) <= 5


def test_runs_and_pvalue():
    assert f.chi2_pvalue(16.0, 16) == pytest.approx(0.4530, abs=2e-3)
    mu, sd = m.expected_runs(8, 10)
    assert mu == pytest.approx(9.889, abs=1e-3)
    assert sd == pytest.approx(2.0, abs=0.05)
    assert f.sign_counts(np.array([1.0, -1.0, 2.0])) == (2, 1)
