"""Chapter 30 chamber lessons: hand-checked values of lib_c."""
import math
import sys
import os

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from homayoun.chapters import load  # noqa: E402

lc = load(30, "lib_c")


def test_gas_density_and_centre_g():
    assert lc.rho_gas() == pytest.approx(0.016607, rel=1e-4)
    assert lc.g_at(lc.z_centre()) == pytest.approx(5.0533, rel=1e-4)


def test_tc99m_response_hand_value():
    # 0.89 x 140511 eV x 0.9259 x 3.464e-3 / 26.4 eV x 1e6 x e = 2.434 pA/MBq
    assert lc.k_resp("Tc-99m") == pytest.approx(2.4343, rel=2e-4)
    assert lc.k_resp("F-18") / lc.k_resp("Tc-99m") == pytest.approx(5.341, rel=1e-3)


def test_column_height_and_mean_path():
    assert lc.column_height(5.0, 1.1) == pytest.approx(1.315, rel=1e-3)
    assert 8.0 / (3.0 * math.pi) == pytest.approx(0.8488, rel=1e-3)


def test_lead_sleeve_removes_tc_not_mo():
    assert lc.lead_filtered_k("Tc-99m", 6.0) / lc.k_resp("Tc-99m") < 1e-6
    assert lc.lead_filtered_k("Mo-99", 6.0) / lc.k_resp("Mo-99") > 0.4
