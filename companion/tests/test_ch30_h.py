"""Chapter 30 budget lessons: checks of the HPGe pair covariance and the budgets."""
import math
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from homayoun.chapters import load  # noqa: E402
k = load(30, "calib")
hp = load(30, "l_h_hpge")


def test_same_energy_ratio_has_no_uncertainty():
    fit = k.fit_efficiency(k.calibration_record())
    p = hp.pair(fit, 208.3662, 208.3662)
    assert p["rho"] == pytest.approx(1.0, abs=1e-9)
    assert p["ratio"] == pytest.approx(0.0, abs=1e-6)


def test_ratio_smaller_than_quadrature_for_close_lines():
    fit = k.fit_efficiency(k.calibration_record())
    p = hp.pair(fit, 112.9498, 208.3662)
    assert p["ratio"] < p["quad"] and p["rho"] > 0.9


def test_dc_budget_hand_sum():
    rows = k.dc_budget("F-18")
    s = sum(x["cu"] ** 2 for x in rows)
    assert math.sqrt(s) == pytest.approx(0.017358, rel=1e-3)
    assert k.combine(rows)["U"] == pytest.approx(2 * math.sqrt(s))
