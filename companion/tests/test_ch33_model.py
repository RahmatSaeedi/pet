"""Chapter 33 tests (hand-checked values).  Handover schema: D-929, tags a/b/c/m."""
import json
import math
import os

import numpy as np
import pytest

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(33, "model")


def test_narrow_beam_mixture_matches_nist():
    w = m.make_medium("water")
    t = m.nist_table("water")
    nist = float(np.exp(np.interp(0.0, np.log(t[:, 0]), np.log(t[:, 1]))))
    assert float(w.mu_rho(1.0, "total_with_coh")) == pytest.approx(nist, rel=1e-3)


def test_hvl_concrete_one_mev():
    c = m.make_medium("concrete")
    assert math.log(2) / float(c.mu(1.0)) == pytest.approx(4.65, abs=0.05)


def test_klein_nishina_total_known_limits():
    # Thomson limit: sigma -> 8 pi r_e^2 / 3 = 0.6652 b (units of r_e^2: 8 pi / 3)
    assert float(m.kn_total_per_electron(1e-4)) == pytest.approx(8 * math.pi / 3, rel=1e-3)


def test_sievert_line_point_limit():
    # far from a short line the exact result tends to L/(4 pi a^2)
    a, L = 1000.0, 10.0
    exact = m.sievert_line(a, -L / 2, L / 2, 0.0)
    assert exact == pytest.approx(L / (4 * math.pi * a**2), rel=1e-4)


def test_disk_unshielded_closed_form():
    assert m.disk_on_axis(30.0, 20.0, 0.0) == pytest.approx(0.25 * math.log(1 + (20 / 30) ** 2))


def test_removal_water_reproduces_input():
    h = m.removal_hydrogen()
    assert m.sigma_removal({"H": 0.111898, "O": 0.888102}, 1.0, h) == pytest.approx(0.1030, rel=1e-9)


def test_removal_diffusion_boundary_and_decay():
    f, s = m.removal_diffusion_plane(np.array([0.0, 50.0]), 0.11, 0.9, 0.0066)
    assert s[0] == pytest.approx(0.0, abs=1e-12) and f[1] < 1e-2


def test_gp_reduces_to_linear_when_K_is_one():
    # K = c X^a + d(...) = 1 with c=1, a=0, d=0  ->  B = 1 + (b-1) X
    assert float(m.gp_buildup(3.0, 2.0, 1.0, 0.0, 14.0, 0.0)) == pytest.approx(1.0 + 3.0)


def test_buildup_water_one_mev_vs_independent_value():
    med = m.make_medium("water")
    r = m.point_buildup(med, 1.0, np.arange(0, 2.01, 0.5), n_hist=100000, n_batch=10, seed=1)
    b = float(m.interp_B(r, np.array([1.0]))[0])
    assert 1.95 < b < 2.25


def test_handover_schema():
    path = os.path.join(ROOT, "companion", "ch33", "expected", "handover.json")
    if not os.path.exists(path):
        pytest.skip("run companion/ch33/handover.py first")
    d = json.load(open(path, encoding="utf-8"))
    assert d
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
