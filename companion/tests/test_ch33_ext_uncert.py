"""Chapter 33 lesson h2 (uncertainty of a shielded response)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

lu = load(33, "l_uncert")


def _case(b_of_x):
    x = np.linspace(0.2, 16.0, 400)
    return {"mfp": x, "B": b_of_x(x), "se": 0.001 * b_of_x(x)}


def test_no_buildup_slope_is_one():
    case = _case(lambda x: np.ones_like(x))
    assert lu.slope(case, 4.0) == pytest.approx(1.0, abs=1e-9)


def test_linear_buildup_slope_by_hand():
    # B = 1 + X: S = 1 - 1/(1+X) = 0.8 at X = 4
    case = _case(lambda x: 1.0 + x)
    assert lu.slope(case, 4.0) == pytest.approx(0.8, abs=1e-3)


def test_log_T_matches_exp_times_B():
    case = _case(lambda x: 1.0 + x)
    assert float(lu.log_T(case, 2.0)) == pytest.approx(-2.0 + math.log(3.0),
                                                       abs=1e-3)


def test_first_order_sd_equals_X_times_sigma_for_pure_exponential():
    case = _case(lambda x: np.ones_like(x))
    rng = np.random.default_rng(1)
    z = rng.normal(0.0, 0.01, 200000)
    T = np.exp(lu.log_T(case, 2.0 * np.exp(z)) - lu.log_T(case, 2.0))
    assert T.std() == pytest.approx(2.0 * 0.01, rel=0.03)


def test_mean_of_output_exceeds_output_of_mean_for_convex_response():
    case = _case(lambda x: np.ones_like(x))
    z = np.random.default_rng(2).normal(0.0, 0.2, 200000)
    T = np.exp(lu.log_T(case, 4.0 * np.exp(z)) - lu.log_T(case, 4.0))
    assert T.mean() > 1.0


def test_skew_of_symmetric_sample_is_zero():
    assert lu.skew(np.array([-2.0, -1.0, 0.0, 1.0, 2.0])) == pytest.approx(0.0)


def test_composition_factor_is_small_in_compton_region():
    sym, w, mr = lu.element_mu_rho()
    z = lu.sample_lnX(20000, np.random.default_rng(3), w, mr, ("w",))
    assert z.std() < 0.005
    assert w.sum() == pytest.approx(1.0)
