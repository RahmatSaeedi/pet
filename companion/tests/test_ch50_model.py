r"""Chapter 50 model tests (hand-checked closed forms and the published hand-over)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(50, "model")

R = 8.314462618


def test_water_ionic_product_and_neutral_ph():
    # at the reference temperature the correction vanishes
    assert abs(m.pkw(25.0, 13.995, 55800.0, R) - 13.995) < 1e-12
    # van't Hoff: hotter water has a smaller pKw, and neutral pH is half of it
    assert m.pkw(38.0, 13.995, 55800.0, R) < 13.995
    assert abs(m.neutral_pH(m.pkw(38.0, 13.995, 55800.0, R)) - 6.7933) < 1e-3
    # closed form check of the coefficient dH/(R ln10)
    c = 55800.0 / (R * math.log(10.0))
    expect = 13.995 + c * (1.0 / 311.15 - 1.0 / 298.15)
    assert abs(m.pkw(38.0, 13.995, 55800.0, R) - expect) < 1e-9


def test_iapws_pkw_check_value():
    c = load(50, "common")
    assert abs(m.pkw_iapws(300.0, 1.0, c.KWI) - 13.906672) < 2e-6      # Table 2 of the release
    assert abs(c.pkw(25.0) - 13.994) < 2e-3
    assert abs(c.pkw(38.0) / 2 - 6.796) < 1e-3


def test_ion_conductivities_from_diffusion():
    c = load(50, "common")
    # handbook-like values at 25 C: H+ about 350, OH- about 198, Cl- about 76, HCO3- about 44.5
    for ion, ref in (("H", 349.8), ("OH", 198.6), ("Cl", 76.35), ("HCO3", 44.5), ("SO4", 80.0)):
        assert abs(c.LAM[ion] / ref - 1.0) < 0.01, ion


def test_aluminium_solubility():
    c = load(50, "common")
    g, a = m.al_logk(c.SPEC, "gibbsite"), m.al_logk(c.SPEC, "amorphous")
    assert abs(g[4] + 14.59) < 1e-9                                      # 8.11 - 22.7
    pg, sg = m.al_minimum(g)
    pa, sa = m.al_minimum(a)
    assert abs(pg - pa) < 1e-6 and abs(sa / sg - 10 ** (10.8 - 8.11)) < 1e-6
    f = lambda x: sum(m.al_solubility(x, g))
    assert f(pg - 0.1) > sg < f(pg + 0.1)
    # pH 4: 3.9 mg/L, not g/L
    assert abs(f(4.0) * 26.98e3 - 3.85) < 0.02


def test_pit_radius_and_stokes():
    # r dr/dt = const: four times the time gives twice the depth
    a = m.pit_radius_cm(1e6, 1e-6, 0.3, 26.98, 3, 2.70, 96485.0)
    assert abs(m.pit_radius_cm(4e6, 1e-6, 0.3, 26.98, 3, 2.70, 96485.0) / a - 2.0) < 1e-12
    n, r = 200000, 1e-9
    k = 1e-6 * 0.3 * 26.98 / (3 * 96485.0 * 2.70)
    # midpoint integration of r2 instead of r
    assert abs(math.sqrt(sum(2 * k * 1e6 / n for _ in range(n))) / a - 1.0) < 1e-9
    assert abs(m.stokes_m_s(20e-6, 3000, 993, 6.8e-4) / m.stokes_m_s(10e-6, 3000, 993, 6.8e-4) - 4.0) < 1e-12


def test_exchange_and_mixed_bed():
    x = m.stage_remaining_fraction(1.5, 1.0e-3, 0.018)
    y = 1.0e-3 * (1.0 - x) / 0.018
    assert abs(y / (1.0 - y) * (1.0 - x) / x - 1.5) < 1e-9          # mass action closes
    cation_only = m.mixed_bed_leakage(0.05, 1.0e-3, 1.5)
    mixed = m.mixed_bed_leakage(0.05, 1.0e-7, 1.5)
    assert abs(cation_only / mixed - 1.0e4) < 1e-6
    assert abs(m.mtz_utilisation(3.0, 14.4) - (1.0 - 3.0 / 28.8)) < 1e-15
    assert abs(m.bed_life_d(0.7, 1.8, 20.0, 0.05) - 504.0) < 1e-9


def test_loop_and_filter():
    k = m.removal_rate_per_s(0.9, 5.0 / 3600.0, 200.0) * 3600.0
    assert abs(k - 0.0225) < 1e-12
    assert abs(m.time_to_factor(10.0, k) - math.log(10.0) / 0.0225) < 1e-9
    # steady concentration with no decay does not depend on the volume
    c200 = m.steady_concentration(1.0, 0.9 * 5.0 / 3600.0 / 200.0, 0.0, 200.0)
    c240 = m.steady_concentration(1.0, 0.9 * 5.0 / 3600.0 / 240.0, 0.0, 240.0)
    assert abs(c200 / c240 - 1.0) < 1e-12
    beta = m.beta_from_filter(3.0, 1.0)
    assert abs(beta - math.exp(3.0)) < 1e-12
    assert abs(m.efficiency_from_beta(beta) - (1.0 - math.exp(-3.0))) < 1e-15


def test_darcy_and_cake():
    q = 5.0 / 3600.0 / 0.5
    d0 = m.darcy_dp_Pa(6.8e-4, q, 0.010, 1e-12)
    assert abs(d0 - 18889.0) < 1.0
    # cake equals the clean drop at m/A = L/(k alpha)
    mA = 0.010 / (1e-12 * 5e11)
    assert abs(m.cake_dp_Pa(6.8e-4, q, 5e11, mA) - d0) < 1e-6


def test_activation_and_evaporation():
    f = m.core_fraction(1000.0 / 3600.0, 0.1958, 200.0)
    assert abs(f - 2.72e-4) < 1e-6
    assert abs(m.core_fraction(1000.0 / 3600.0, 0.1958, 240.0) * 1.2 - f) < 1e-12
    assert abs(m.activation_rate_per_atom(1e-23, 1e13, f) - 1e-23 * 1e13 * f) < 1e-30
    assert abs(m.concentration_by_evaporation(1.0, 200.0, 0.2023, 100.0) - 200.0 / (200.0 - 20.23)) < 1e-12


def test_handover_schema_and_values():
    path = os.path.join(ROOT, "companion", "ch50", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) == 31
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
    assert abs(d["water.neutral_pH_38C"]["value"] - 6.7958) < 1e-3
    assert abs(d["al.solubility_minimum_pH"]["value"] - 6.3260) < 1e-3
    assert abs(d["resin.front_capacity_used"]["value"] - 0.8958) < 1e-3
    assert abs(d["loop.efold_time_register_volume"]["value"] - 44.444) < 1e-2
    assert abs(d["loop.efold_time_geometry_volume"]["value"] / d["loop.efold_time_register_volume"]["value"] - 1.2) < 1e-9


def test_balanced_load_range_and_stopped_loop():
    q = load(50, "l_q")
    # the balance of the lesson by hand: kL A = 1.728 m3/h against 4.5 m3/h
    a, x = q.air_load(2.0e-5)
    assert abs(x - 1.728 / (1.728 + 4.5)) < 1e-12
    path = os.path.join(ROOT, "companion", "ch50", "expected", "handover.json")
    d = {k: v["value"] for k, v in json.load(open(path, encoding="utf-8")).items()}
    assert abs(a - d["load.co2_stirred_surface"]) < 1e-12
    assert d["load.total_low"] < 0.05 < d["load.total_middle"] < d["load.total_high"] < d["load.co2_ceiling_stirred_surface"]
    # 20 L with equal numbers of sites: 20 / (1/1.85 + 1/1.2)
    assert abs(d["resin.mixed_bed_sites_each_kind"] - 20.0 / (1 / 1.85 + 1 / 1.2)) < 1e-9
    # Mn-56 follows its target after the loop stops: step the two balances in time
    k, lam = 0.0225 * 24, math.log(2.0) / (2.5789 / 24)
    t, n, dt = 0.0, 1.0, 1e-4
    while t < 3.0 - 1e-9:
        n += dt * ((lam + k) * (1 + k * t) - lam * n)
        t += dt
    s = q.stopped()
    assert abs(n / s["rows"]["Mn-56"][1] - 1.0) < 2e-3
