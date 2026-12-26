r"""Chapter 45 model tests (hand-checked closed forms and published hand-over)."""
import json
import math
import os

import numpy as np

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(45, "model")


def test_harmonic_resonance_and_isolation_threshold():
    assert abs(m.harmonic_amp(1.0, 0.05) - 10.0) < 1e-12
    assert abs(m.transmissibility(math.sqrt(2.0), 0.10) - 1.0) < 1e-12
    assert abs(m.harmonic_amp(2.0, 0.02) - 1.0 / math.sqrt(9.0 + 0.08 ** 2)) < 1e-12


def test_log_decrement_hand_value():
    delta = m.log_decrement(12.0, 9.0)
    assert abs(delta - math.log(4.0 / 3.0)) < 1e-15
    assert abs(m.zeta_from_delta(delta) - 0.0457) < 1e-4


def test_two_storey_modes_participation_and_effective_mass():
    M, K = m.shear_matrices([1e5, 1e5], [1e8, 1e8])
    w, ph = m.modes(M, K)
    lam = w ** 2
    assert abs(lam[0] - 1000.0 * (3.0 - math.sqrt(5.0)) / 2.0) < 1e-6
    assert abs(lam[1] - 1000.0 * (3.0 + math.sqrt(5.0)) / 2.0) < 1e-6
    gam, meff = m.participation(M, ph)
    assert abs(meff.sum() - 2.0e5) < 1e-6
    assert abs(meff[0] - 1.8944e5) < 5.0
    assert np.allclose((ph * gam).sum(axis=1), 1.0, atol=1e-12)


def test_cqc_closed_form_matches_definition_and_limits():
    assert abs(m.cqc_rho(0, 0.05, 0.05, 1.0, 1.0) - 1.0) < 1e-12
    for (zi, zj, r) in ((0.05, 0.05, 1.1), (0.05, 0.05, 2.0), (0.02, 0.05, 1.04), (0.10, 0.10, 1.1)):
        a = m.cqc_rho(0, zi, zj, 1.0, r)
        b = m.rho_white_noise(1.0, r, zi, zj)
        assert abs(a - b) < 1e-4, (zi, zj, r)
    assert abs(m.cqc_rho(0, 0.05, 0.05, 1.0, 1.1) - 0.5232153) < 1e-6
    assert abs(m.cqc_rho(0, 0.05, 0.05, 1.0, 2.0) - 0.0184865) < 1e-6


def test_rayleigh_two_reference_frequencies():
    a0, a1 = m.rayleigh(10.0, 40.0, 0.05, 0.05)
    assert abs(a0 - 0.8) < 1e-12 and abs(a1 - 0.002) < 1e-15
    assert abs(m.rayleigh_zeta(a0, a1, 10.0) - 0.05) < 1e-12
    assert abs(m.rayleigh_zeta(a0, a1, 20.0) - 0.04) < 1e-12


def test_equivalent_damping_of_elastic_perfectly_plastic_loop():
    assert abs(m.eqz_ep(3.0) - 2.0 * 2.0 / (3.0 * math.pi)) < 1e-12
    assert m.eqz_ep(1.0) == 0.0
    assert m.eqz_ep(1e9) < 2.0 / math.pi


def test_handover_schema_and_values():
    path = os.path.join(ROOT, "companion", "ch45", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) == 18
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
    # D-929: the source is authored per key (nine or more keys never touch the Chapter 42 PGA)
    assert len({v["source"] for v in d.values()}) >= 8
    assert "isrs.tuned_top_floor_Sa_mean_3pct" in d and "isrs.tuned_amplification_mean_3pct" not in d
    assert abs(d["modal.bldg3.f1"]["value"] - 20.0 / (2.0 * math.pi)) < 1e-9
    assert abs(d["anchor.skid.uplift_onset"]["value"] - 0.8 / 1.4) < 1e-12
    assert abs(d["category.median_capacity_over_design_SC_D"]["value"] - 2.5521) < 1e-4
    assert abs(d["modal.bldg3.base_shear_cqc"]["value"] / d["modal.bldg3.base_shear_history"]["value"] - 0.9785) < 1e-4


def test_fast_recurrence_equals_step_by_step():
    acc = np.random.default_rng(1).normal(size=400)
    a = m.sdof_history(acc, 0.01, 12.0, 0.03)
    b = m.sdof_fast(acc, 0.01, 12.0, 0.03)
    assert np.allclose(np.asarray(a[0]), np.asarray(b[0]), atol=1e-10)


def test_published_four_storey_frame():
    # M. Austin, ALADDIN example (A-898): masses roof first, stiffnesses roof first
    M, K = m.shear_matrices([4500.0, 3000.0, 3000.0, 1500.0], [3.2e6, 2.4e6, 1.6e6, 0.8e6])
    w, ph = m.modes(M, K)
    assert np.allclose(w[:3] ** 2, [117.8, 586.5, 1125.0], rtol=2e-4)
    gam, meff = m.participation(M, ph)
    V = meff[:3] * np.array([4.13122, 3.21070, 2.36550])
    assert abs(math.sqrt((V ** 2).sum()) - 39510.0) < 10.0


def test_puzzle_two_causes_multiply():
    V = json.load(open(os.path.join(ROOT, "companion", "ch45", "expected", "valid.json"), encoding="utf-8"))
    assert abs(V["story_low"] - 0.6902) < 1e-3 and abs(V["story_up"] - 2.4522) < 1e-3
    a = V["story_up"]
    T, S = 39.24 * (a - 0.8) / 3.0, 39.24 * a / 4.0
    assert abs(T / 30.0 + S / 25.0 - V["story_lin_up"]) < 1e-9
    assert V["story_cpl_4"] < V["story_up"]
