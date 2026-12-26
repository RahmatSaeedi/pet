"""Chapter 33 lesson d4 (five materials on one basis): hand-checked values."""
import math

import pytest

from homayoun.chapters import load

lm = load(33, "l_materials")


def _rows():
    return lm.compare(lm.media())


def _get(E, name):
    return next(r for r in _rows() if r[0] == E and r[1] == name)


def test_concrete_hvl_one_mev():
    # ln 2 / 0.14912 = 4.648 cm
    assert _get(1.0, "concrete")[3] == pytest.approx(4.648, abs=0.002)


def test_ten_tvl_mass_thickness_is_10_ln10_over_mass_coefficient():
    r = _get(1.0, "water")
    assert r[5] == pytest.approx(10 * math.log(10) / r[2], rel=1e-9)
    assert r[5] == pytest.approx(325.9, abs=0.1)


def test_rankings_reverse_at_one_mev():
    thin, light = lm.rankings(_rows())[1.0]
    assert thin[0] == "lead" and thin[-1] == "water"
    assert light[0] == "water" and light[-1] == "iron"


def test_lead_is_lightest_at_half_mev_and_below():
    for E in (0.1, 0.3, 0.511):
        assert lm.rankings(_rows())[E][1][0] == "lead"


def test_lead_mass_efficiency_collapses_to_a_minimum_near_3_5_mev():
    grid, mur, i_min, cross, sh = lm.lead_scan(lm.media())
    assert 3.0 < grid[i_min] < 4.0
    assert mur["lead"][i_min] == pytest.approx(0.0415, abs=0.0005)
    assert cross["iron"] == []
    assert len(cross["concrete"]) == 2 and len(cross["water"]) == 2


def test_lead_pair_share_two_mev():
    sh = lm.lead_scan(lm.media())[4]
    assert sh[2.0][2] == pytest.approx(0.1203, abs=0.001)
    assert sum(sh[2.0]) == pytest.approx(1.0, abs=1e-9)
