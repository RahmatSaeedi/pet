"""Chapter 19 model tests (hand-checked values)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(19, "model")

A, C, KM, KC, H = 0.255e-3, 0.38e-3, 50.0, 180.0, 18485.0
Q3 = 8.991e8


def test_deposit_bounds():
    comp = {"EFR": 169.13, "ENP": 4.82765, "END": 0.00807427, "ER": 194.077}
    lo, hi = m.deposit_bounds(comp)
    assert lo == pytest.approx(0.8715, abs=1e-4)
    assert hi == pytest.approx(0.9751, abs=1e-4)


def test_composite_series_resistances():
    res = m.composite(Q3, A, C, KM, KC, H, 40.0)
    qs = Q3 * A
    assert res["R_tot"] == pytest.approx(A / (2 * KM) + C / KC + 1 / H)
    assert res["T"]["centre"] - 40.0 == pytest.approx(qs * res["R_tot"])
    # mean meat temperature is two thirds of the meat drop above its surface
    drop = res["T"]["centre"] - res["T"]["meat_surface"]
    assert res["T"]["mean_meat"] - res["T"]["meat_surface"] == pytest.approx(2 / 3 * drop)


def test_asym_symmetric_and_balance():
    R = C / KC + 1 / H
    s = m.asym(Q3, A, KM, R, R, 40.0, 40.0)
    assert s["x0"] == pytest.approx(0.0, abs=1e-15)
    a = m.asym(Q3, A, KM, R, C / KC + 1 / (0.6 * H), 40.0, 40.0)
    assert a["qL"] + a["qR"] == pytest.approx(2 * Q3 * A)
    assert a["x0"] > 0  # the maximum moves towards the worse-cooled face


def test_fv_second_order_and_exact_centre():
    exact = m.composite(Q3, A, C, KM, KC, H, 40.0)["T"]["centre"]
    errs = []
    for n in (4, 8):
        xc, T, _ = m.fv_half_plate(n, n, Q3, A, C, KM, KC, H, 40.0)
        errs.append(T[0] - (exact - Q3 * xc[0] ** 2 / (2 * KM)))
    assert errs[0] / errs[1] == pytest.approx(4.0, rel=1e-6)


def test_chopped_cosine():
    assert m.chopped_cosine_fz(0.6, 0.76) == pytest.approx(1.3111, abs=1e-4)
    assert m.chopped_cosine_fz(0.6, 0.63) == pytest.approx(1.5002, abs=1e-4)
    assert m.delta_for_fz(0.6, 1.5) == pytest.approx(0.01505, abs=2e-5)


def test_smax_and_numeric_axial():
    Hm, Ht = 0.6, 0.76
    s = m.s_max(8.675, 3.0059e5, 1 / H, Hm, Ht)
    assert s == pytest.approx(0.0665, abs=2e-4)
    z = np.linspace(0, Hm, 2001)
    f = np.cos(math.pi * (z - Hm / 2) / Ht) * m.chopped_cosine_fz(Hm, Ht)
    Tb, _ = m.axial_numeric(z, f, 38.0, 8.675, 1.0, 0.0)
    assert Tb[0] == pytest.approx(38.0 + 8.675, abs=1e-6)    # bottom = outlet
    assert Tb[-1] == pytest.approx(38.0)


def test_biot_small_limit_and_maxwell():
    lam = m.biot_roots(0.01, 1)[0]
    assert lam ** 2 == pytest.approx(0.01, rel=0.01)
    assert m.maxwell(237.0, 0.0, 0.0) == pytest.approx(237.0)
    k = m.maxwell(237.0, 10.0, 0.4)
    lo, hi = m.wiener_bounds(237.0, 10.0, 0.4)
    assert lo < k < hi
    assert m.maxwell_phi(237.0, 10.0, k) == pytest.approx(0.4)


def test_kirchhoff_constant_k_limit():
    assert m.kvar_centre(Q3, A, KM, 0.0, 50.0, 60.0) == pytest.approx(60.0 + Q3 * A * A / (2 * KM))


def test_nonuniform_ratio():
    assert m.nonuniform_drop_ratio(0.0) == 1.0
    r = m.nonuniform_drop_ratio(0.05)
    u = math.acosh(1.05)
    assert r == pytest.approx(1 - u * u / 12, abs=1e-4)


# --- the numbers that the lessons work out by hand ---------------------------
HW = 17011.0                      # W/(m2 K), Chapter 13 value used in the chapter
QS = 2.2926e5                     # W/m2, mean plate


def test_four_cell_march_equals_solver():
    """The hand march of @tbl-ch19-fv4 and the linear solver give the same cells."""
    dx = C / 2, A / 2
    T = 42.8131 + QS * (dx[0] / 2 / KC + 1 / HW)            # outer clad cell
    T += QS * dx[0] / KC                                    # inner clad cell
    T += QS * (dx[0] / 2 / KC + dx[1] / 2 / KM)             # outer meat cell
    T += QS / 2 * dx[1] / KM                                # inner meat cell
    xc, Tfv, _ = m.fv_half_plate(2, 2, QS / A, A, C, KM, KC, HW, 42.8131)
    assert T == pytest.approx(Tfv[0], abs=1e-3)
    exact = m.composite(QS / A, A, C, KM, KC, HW, 42.8131)["T"]["centre"]
    exact -= QS / A * xc[0] ** 2 / (2 * KM)
    assert Tfv[0] - exact == pytest.approx(QS / A * dx[1] ** 2 / (8 * KM), rel=1e-3)


def test_asym_hand_steps():
    R1, R2 = C / KC + 1 / HW, C / KC + 1 / (0.6 * HW)
    s = m.asym(QS / A, A, KM, R1, R2, 42.8131, 42.8131)
    f = 1 + s["x0"] / A
    peak = 42.8131 + f * QS * R1 + QS / A * (f * A) ** 2 / (2 * KM)
    assert f == pytest.approx(1.229, abs=1e-3)
    assert peak == pytest.approx(60.85, abs=0.01)


def test_axial_peak_hand_steps():
    u = math.pi * 0.6 / (2 * 0.76)
    arg = math.atan(9.626 / (2 * 17.67 * math.sin(u)))
    assert arg == pytest.approx(0.2804, abs=2e-4)
    Tw = 38 + 9.626 / 2 * (1 + math.sin(arg) / math.sin(u)) + 17.67 * math.cos(arg)
    assert Tw == pytest.approx(61.20, abs=0.01)
    assert arg * 0.76 / math.pi == pytest.approx(0.0678, abs=1e-4)


def test_particle_share_and_rod():
    v = 4.3979 / (0.744 * 6.8)
    assert v == pytest.approx(0.869, abs=1e-3)
    assert m.maxwell(237.0, 20.0, v) == pytest.approx(40.5, abs=0.1)
    assert m.maxwell_phi(237.0, 20.0, 50.0) == pytest.approx(0.812, abs=1e-3)
    assert 2e4 / (4 * math.pi * 3.0) == pytest.approx(530.5, abs=0.1)
