"""Chapter 33 lesson e3 (fluence, kerma, dose): hand-checked values."""
import math

import pytest

from homayoun.chapters import load

ld = load(33, "l_dose")


def test_kn_fraction_limits_and_one_mev():
    assert ld.kn_transfer_fraction(1e-3) == pytest.approx(0.0, abs=5e-3)
    assert ld.kn_transfer_fraction(1.0) == pytest.approx(0.4400, abs=0.001)
    assert ld.kn_transfer_fraction(0.511) == pytest.approx(0.3445, abs=0.001)


def test_water_to_air_ratio_by_hand():
    # NIST table: 0.02546 / 0.02325 at 0.1 MeV, 1.1123 at 0.511 MeV
    assert ld.ratios(0.1)[1] == pytest.approx(0.02546 / 0.02325, abs=2e-3)
    assert ld.ratios(0.511)[1] == pytest.approx(1.1123, abs=0.001)


def test_k_air_is_energy_times_mu_en():
    E, k, _, _ = (1.0,) + ld.ratios(1.0)
    assert k == pytest.approx(0.02789, abs=1e-4)


def test_water_estimate_agrees_with_nist_within_two_percent():
    for E, _, est, nist, d in ld.water_check():
        assert abs(d) < 0.02


def test_lead_bracket_closes_with_energy_and_edge_is_88_kev():
    ek, rows = ld.lead_bracket()
    assert ek == pytest.approx(0.088, abs=1e-4)
    widths = [r[5] for r in rows]
    assert widths == sorted(widths, reverse=True)
    assert widths[-1] < 0.02 and all(r[1] <= r[2] for r in rows)


def test_water_dose_from_air_kerma_scales_with_ratio():
    assert 1.3451 * ld.ratios(0.511)[1] == pytest.approx(1.496, abs=0.002)
    assert math.isclose(ld.ratios(0.511)[1], 1.1123, abs_tol=1e-3)


def test_nist_lead_inside_bracket_to_half_mev_and_outside_at_one_mev():
    rows = ld.lead_against_nist()
    by = {r[0]: r for r in rows}
    assert all(r[3] <= r[2] for r in rows)           # upper edge bounds mu_en
    assert by[0.511][5] and by[0.3][5] and by[0.15][5]
    assert not by[1.0][5]                            # lower edge is mu_tr only
    assert by[1.0][1] / by[1.0][3] - 1.0 == pytest.approx(0.053, abs=0.002)
    assert by[0.511][3] == pytest.approx(0.08816, rel=1e-3)
