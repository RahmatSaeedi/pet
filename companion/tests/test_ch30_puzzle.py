"""Chapter 30 puzzle and the three-point half-life hand calculation.

The numbers asserted are the ones the text computes by hand
(sec-ch30-h-report, sec-ch30-f-fit); a change in a program that moves them
must also move the prose.
"""
import math
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from homayoun.chapters import load  # noqa: E402

pz = load(30, "puzzle")
f3 = load(30, "l_f_three")
lc = load(30, "lib_c")
model = load(30, "model")


def test_height_factor_closes_the_gap():
    r = pz.readings()
    gap_raw = r["r_dc"] / r["a_hp"] - 1.0
    assert gap_raw == pytest.approx(-0.0808, abs=3e-4)
    cgeo = r["ks"] / r["kv"]
    assert cgeo == pytest.approx(1.0899, abs=3e-4)
    gap = r["r_dc"] * cgeo / r["a_hp"] - 1.0
    assert abs(gap) < 0.005
    assert r["ks"] == pytest.approx(0.4389, abs=1e-4)
    assert r["kv"] == pytest.approx(0.4027, abs=1e-4)


def test_height_factor_hardly_depends_on_the_nuclide():
    """The text proposes F-18 on both holders as the test of the guess."""
    r = pz.readings()
    lu, f18 = r["ks"] / r["kv"], r["ks_f"] / r["kv_f"]
    assert f18 == pytest.approx(1.089, abs=5e-4)
    assert abs(lu / f18 - 1.0) < 0.002


def test_height_factor_from_the_axis_alone():
    """Second route: mean closed-form G on the axis, no absorption in water."""
    h = 5.0 / (math.pi * 1.1 ** 2)

    def mean_g(zb, n=200):
        return sum(lc.g_at(zb + h * (i + 0.5) / n) for i in range(n)) / n

    assert mean_g(8.0) / mean_g(4.2) == pytest.approx(1.0893, abs=2e-4)


def test_isomer_current_goes_the_wrong_way():
    """The isomer raises the reading, so it cannot explain a low one."""
    extra = 4.028e-4 * lc.k_isomer() / lc.k_resp("Lu-177")
    assert extra == pytest.approx(0.0109, abs=3e-4)


def test_three_d_rays_limits():
    """A tiny drop: gas path = point value, water loss = the wall alone."""
    rays = lc.column_rays(12.5, 1e-9, 0.01)
    assert model.column_path(rays) == pytest.approx(lc.g_at(12.5), rel=2e-3)
    d_liq, d_wall, gas = rays
    assert d_liq.max() < 0.03
    assert d_wall.min() >= 0.0999 or d_wall.min() == pytest.approx(0.0, abs=1e-9)
    assert model.container_transmission(1332.5, rays) > model.container_transmission(100.0, rays)


def test_z_uses_standard_uncertainties():
    z = pz.zdiff(1.842, 0.01729, 2.004, 0.0139)
    assert z == pytest.approx((1.842 - 2.004) / math.hypot(1.842 * 0.01729, 2.004 * 0.0139))
    assert z < -3.5


def test_three_point_fit_matches_hand_values():
    n = f3.record()
    assert list(n) == [10013.0, 7430.0, 5336.0]
    w = n
    t = f3.T_MID
    tb = (w * t).sum() / w.sum()
    stt = (w * (t - tb) ** 2).sum()
    assert stt == pytest.approx(1.2950e7, rel=1e-4)
    y = [math.log(x) for x in n]
    yb = sum(a * b for a, b in zip(w, y)) / w.sum()
    sty = sum(a * (b - tb) * (c - yb) for a, b, c in zip(w, t, y))
    th = math.log(2) / (-sty / stt)
    assert th == pytest.approx(66.44, abs=0.01)
