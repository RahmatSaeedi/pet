"""Chapter 32 model tests: hand-checked closed forms and the hand-over schema."""
import json
import math
import os

import numpy as np

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(32, "model")


def test_decay_const():
    assert abs(m.decay_const(math.log(2.0)) - 1.0) < 1e-15


def test_photons_and_energy_sums():
    lines = [(100.0, 0.5), (200.0, 0.25)]
    assert abs(m.photons_per_Bq(lines) - 0.75) < 1e-15
    assert abs(m.energy_per_decay_keV(lines) - 100.0) < 1e-12


def test_air_kerma_constant_hand_case():
    # one line, flat mu_en/rho = 0.03 cm2/g: Gamma = y E mu /(4 pi) in uGy m2/(MBq h)
    Etab = np.array([0.01, 10.0])
    mutab = np.array([0.03, 0.03])
    g = m.air_kerma_constant([(500.0, 1.0)], Etab, mutab)
    expect = 1.0 * 0.5 * 0.03 / (4 * math.pi * 1e4) * m.MEV_J * 1e3 * 1e6 * 3600 * 1e6
    assert abs(g / expect - 1) < 1e-12


def test_inverse_square_in_the_constant():
    # K at r scales as 1/r^2: the constant has a definite unit, doubling the lines doubles it
    Etab = np.array([0.01, 10.0])
    mutab = np.array([0.03, 0.03])
    g1 = m.air_kerma_constant([(500.0, 1.0)], Etab, mutab)
    g2 = m.air_kerma_constant([(500.0, 1.0), (500.0, 1.0)], Etab, mutab)
    assert abs(g2 / g1 - 2.0) < 1e-12


def test_fission_and_growth_limits():
    assert abs(m.fission_rate(10e6, 3.1e10) - 3.1e17) < 1e3
    lam = 0.1
    small = m.n16_activity_conc(1e22, 1e-15, lam, 1e-6)       # lam t << 1: n R lam t
    assert abs(small / (1e22 * 1e-15 * lam * 1e-6) - 1) < 1e-6
    sat = m.n16_activity_conc(1e22, 1e-15, lam, 1e4)           # lam t >> 1: n R
    assert abs(sat / (1e22 * 1e-15) - 1) < 1e-12


def test_delay_is_exponential():
    assert abs(m.after_delay(8.0, math.log(2.0), 3.0) - 1.0) < 1e-12


def test_disc_axis_flux_limits():
    assert abs(m.disc_axis_flux(2.0, 3.0, 0.0) - 1.0) < 1e-15           # phi_in/2 at the disc
    far = m.disc_axis_flux(2.0, 3.0, 1e4)
    assert abs(far / (2.0 * 9.0 / (4 * 1e8)) - 1) < 1e-3                # phi a^2/(4 z^2)


def test_tube_production_long_tube_limit():
    p = m.tube_production(1.0, 1.0, 1.0, 3.0, 1e6)
    assert abs(p / (math.pi * 27.0 / 2) - 1) < 1e-5                     # n sigma pi a^3 phi / 2


def test_room_flux_scales_with_albedo():
    a = m.room_flux(1e12, 1e6, 0.90)
    b = m.room_flux(1e12, 1e6, 0.95)
    assert abs(b / a - 2.0) < 1e-12


def test_inventory_jump_and_decay():
    lam = {"x": math.log(2.0)}
    A = m.inventory([0.0, 1.0, 2.5, 3.0], [(1.0, 3.0, 8.0, "x")], lambda n: lam[n])
    assert A[0, 0] == 0.0 and abs(A[1, 0] - 8.0) < 1e-12
    assert abs(A[2, 0] - 8.0 * 2 ** -1.5) < 1e-12 and A[3, 0] == 0.0


def test_uniform_cylinder_escape_limits():
    assert abs(m.uniform_cylinder_escape(1e-9, 10.0) - 1.0) < 1e-6
    t = m.uniform_cylinder_escape(0.0958, 12.0)
    assert math.exp(-0.0958 * 8 * 12.0 / (3 * math.pi)) < t < 1.0       # Jensen lower bound


def test_handover_schema():
    p = os.path.join(ROOT, "companion", "ch32", "expected", "handover.json")
    d = json.load(open(p, encoding="utf-8"))
    assert len(d) > 20
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
