"""Chapter 39 model tests: closed forms by hand and the hand-over schema."""
import json
import math
import os

import numpy as np

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(39, "model")


def test_plume_integrates_to_unit_flux():
    sy, sz, H, u = 20.0, 12.0, 30.0, 5.0
    ys = np.linspace(-8 * sy, 8 * sy, 801)
    zs = np.linspace(0.0, 30 * sz, 3001)
    Y, Z = np.meshgrid(ys, zs)
    C = m.plume(1.0, u, Y, Z, H, sy, sz)
    flux = u * np.trapezoid(np.trapezoid(C, ys, axis=1), zs)
    assert abs(flux - 1.0) < 1e-6


def test_ground_value_is_twice_the_free_value():
    sy, sz, H, u = 20.0, 12.0, 20.0, 5.0
    free = m.plume(1.0, u, 0.0, 0.0, H, sy, sz) / 2.0
    # at z = 0 the image equals the direct term, so the plume is twice 'free'
    assert abs(m.chi_q_ground(u, H, sy, sz) / (2.0 * free) - 1) < 1e-12


def test_hand_value_chi_q():
    # u=5, H=30, sy=22.354, sz=11.947 -> 1/(pi 5 sy sz) exp(-H^2/2/sz^2)
    v = m.chi_q_ground(5.0, 30.0, 22.354, 11.947)
    by_hand = 1 / (math.pi * 5 * 22.354 * 11.947) * math.exp(-0.5 * (30 / 11.947) ** 2)
    assert abs(v / by_hand - 1) < 1e-12


def test_maximum_condition_equal_ratio():
    # sy proportional to sz: maximum where sz = H/sqrt2, value 2/(e pi u H^2) / (sy/sz)
    H, u, k = 30.0, 4.0, 2.0
    szs = np.linspace(5, 60, 200001)
    chi = m.chi_q_ground(u, H, k * szs, szs)
    j = int(np.argmax(chi))
    assert abs(szs[j] - m.sz_at_max(H)) < 1e-3
    assert abs(chi[j] / m.chi_q_max_value(u, H, k) - 1) < 1e-8


def test_well_mixed_limit_of_lid():
    sy, sz, H, u, L = 100.0, 5000.0, 30.0, 4.0, 500.0
    lid = m.plume_lid(1.0, u, 0.0, 10.0, H, sy, sz, L, nimg=40)
    assert abs(lid / m.well_mixed_chi_q(u, sy, L) - 1) < 1e-4


def test_box_model_steady_state_and_limit():
    R, lam, v = 5.0e8, 1.0e-4, 3.0e-4
    assert abs(m.box_activity(R, lam, v, 1e9) / (R * lam / (lam + v)) - 1) < 1e-12
    assert abs(m.box_release_rate(R, lam, v) / (v * lam * R / (lam + v)) - 1) < 1e-12
    # v >> lam: every atom is vented, release in Bq/s = lam R / 1 (activity of the atoms)
    assert abs(m.box_release_rate(R, lam, 1.0) / (lam * R) - 1) < 1e-3


def test_release_integral_by_numerical_sum():
    A0, lam, v = 1.0, 2e-4, 5e-4
    t = np.linspace(0, 200000, 400001)
    num = np.trapezoid(v * A0 * np.exp(-(lam + v) * t), t)
    assert abs(num / m.box_release_integral(A0, lam, v) - 1) < 1e-6


def test_puff_time_integral_equals_plume():
    u, x, H, sy, sz = 5.0, 1000.0, 30.0, 68.7, 30.4
    ts = np.linspace(x / u - 150, x / u + 150, 30001)
    cs = np.array([float(m.puff(1.0, u, t, x, 0.0, 0.0, H, sy, sy, sz)) for t in ts])
    assert abs(np.trapezoid(cs, ts) / m.puff_time_integrated_ground(1.0, u, 0.0, H, sy, sz) - 1) < 1e-9


def test_klein_nishina_limits():
    assert abs(m.klein_nishina_sigma(1e-9) / (8 * math.pi / 3 * m.R_E ** 2) - 1) < 1e-6
    # 1 MeV: 0.2112 barn (hand value of the Klein-Nishina formula)
    assert abs(m.klein_nishina_sigma(1.0) * 1e28 - 0.2112) < 5e-4


def test_e2_identity():
    x = 0.7
    assert abs(m.e2(x) - (math.exp(-x) - x * m.e1(x))) < 1e-12
    assert abs(m.cloud_layer_fraction(1.0, 1e-9) - 0.0) < 1e-6
    assert abs(m.cloud_layer_fraction(1.0, 50.0) - 1.0) < 1e-12


def test_thyroid_dose_by_hand():
    p = {"uptake_fraction": 0.3, "mass_kg": 0.02, "biological_half_life_d": 80.0,
         "beta_absorbed_fraction": 1.0, "gamma_absorbed_fraction": 0.05}
    d, te = m.thyroid_dose_per_bq_intake(8.0, 0.2, 0.4, p)
    te_h = 8.0 * 80.0 / 88.0
    lam = math.log(2) / (te_h * 86400)
    by_hand = 0.3 / lam * (0.2 + 0.05 * 0.4) * 1.602176634e-13 / 0.02
    assert abs(d / by_hand - 1) < 1e-12 and abs(te - te_h) < 1e-12


def test_sector_average_integrates_to_gaussian_mean():
    # sector average over n sectors times the number of sectors times the arc
    # of one sector is the crosswind integral of the plume: sqrt(2/pi)/(sz u) exp(.)
    u, H, sz, x = 4.0, 30.0, 20.0, 800.0
    arc = 2 * math.pi * x / 16
    crosswind_int = m.sector_chi_q(u, H, sz, x) * arc
    assert abs(crosswind_int / (math.sqrt(2 / math.pi) / (sz * u) * math.exp(-0.5 * (H / sz) ** 2)) - 1) < 1e-12


def test_handover_schema_and_tags():
    p = os.path.join(ROOT, "companion", "ch39", "expected", "handover.json")
    if not os.path.exists(p):
        return
    h = json.load(open(p, encoding="utf-8"))
    assert len(h) > 20
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert v["note"] and v["source"] and v["retrieved"], k
    # the sigma coefficients themselves are never published as keys
    assert not any(k.startswith("sigma.fit") for k in h)
    assert all(v["tag"] == "m" for v in h.values())


def test_briggs_sigma_by_hand():
    d = {"ay": 0.08, "az": 0.06, "bz": 0.0015, "nz": -0.5}
    sy, sz = m.briggs_sigma(d, 1000.0)
    assert abs(sy - 80.0 / math.sqrt(1.1)) < 1e-9
    assert abs(sz - 60.0 / math.sqrt(2.5)) < 1e-9


def test_jet_rise_vanishes_when_wind_equals_exit_speed():
    assert m.momentum_rise(8.0, 1.0, 8.0) == 0.0
    assert m.momentum_rise(8.0, 1.0, 9.0) == 0.0
    assert abs(m.momentum_rise(8.0, 1.0, 4.0) - 3.0) < 1e-12


def test_puzzle_ratios_from_the_ground_formula():
    # H 34.1 -> 43.8 m, wind 5.896 -> 6.156 m/s, class D: hand formula
    d = {"ay": 0.08, "az": 0.06, "bz": 0.0015, "nz": -0.5}
    for x, want in ((300.0, 0.177), (2000.0, 0.862)):
        sy, sz = m.briggs_sigma(d, x)
        r = m.chi_q_ground(6.156, 43.80, sy, sz) / m.chi_q_ground(5.896, 34.10, sy, sz)
        assert abs(r - want) < 2e-3


def test_plume_kernel_returns_the_half_space():
    """Energy balance of the buildup: int B e^-x dx = mu / mu_en within 2 %."""
    p = os.path.join(ROOT, "companion", "ch39", "expected", "cloud.txt")
    txt = open(p, encoding="utf-8").read()
    for e in ("0.5", "1", "2"):
        row = [ln.split() for ln in txt.splitlines() if ln.split()[:1] == [e]][0]
        assert abs(float(row[2]) / float(row[3]) - 1) < 0.02


def test_handover_effective_dose_against_the_hand_chain():
    h = json.load(open(os.path.join(ROOT, "companion", "ch39", "expected", "handover.json"), encoding="utf-8"))
    i131 = 8.983e15 * 0.04 * 0.02 * 0.01 * 0.9964 * 0.05 * 1.132e-5 * 1.2 / 3600 * 2.0e-8
    e = h["dose.RC1.vented.effective_inhalation.300m"]["value"]
    assert 0.6 < i131 / e < 0.7      # iodine-131 is about two thirds of the iodine dose


def test_wind_law_at_the_stack_mouth():
    assert abs(m.power_law_wind(5.0, 30.0, 0.15) - 5.896) < 1e-3
    assert abs(m.power_law_wind(5.0, 40.0, 0.15) - 6.156) < 1e-3


def test_puzzle_is_exponent_times_wind():
    d = {"ay": 0.08, "az": 0.06, "bz": 0.0015, "nz": -0.5}
    for x, want in ((300.0, 0.184), (2000.0, 0.900)):
        _, sz = m.briggs_sigma(d, x)
        ex = math.exp((34.10 ** 2 - 43.80 ** 2) / 2 / sz ** 2)
        assert abs(ex - want) < 2e-3
    assert abs(5.896 / 6.156 - 0.958) < 1e-3


def test_class_f_at_two_kilometres():
    # sigma_z = 0.016 x / (1 + 0.0003 x) = 20 m; H 38.44 -> 47.6 m
    d = {"ay": 0.04, "az": 0.016, "bz": 0.0003, "nz": -1.0}
    sy, sz = m.briggs_sigma(d, 2000.0)
    assert abs(sz - 20.0) < 1e-9
    u1, u2 = 2 * 3 ** 0.55, 2 * 4 ** 0.55
    H1 = 30 + 4.876 + 3 * (8 / u1 - 1)
    H2 = 40 + 4.876 * u1 / u2 + 3 * (8 / u2 - 1)
    r = m.chi_q_ground(u2, H2, sy, sz) / m.chi_q_ground(u1, H1, sy, sz)
    assert abs(r - 0.352) < 3e-3


def test_slow_leak_in_four_cases():
    lam = math.log(2) / 8.03 / 24
    for v, dep, want in ((0.1, 0, 0.965), (0.1, 0.1386, 0.413),
                         (0.03 / 24, 0, 0.258), (0.03 / 24, 0.1386, 0.0087)):
        assert abs(v / (v + lam + dep) - want) < 2e-3


def test_line_source_estimate_of_the_cloud():
    k = 38561 / 5.896 * 1.284 * 1.602e-13 * 0.00265 / (4 * 34.1) * 3600e9
    assert abs(k - 0.094) < 1e-3


def test_noble_gas_against_iodine_depends_on_the_pool():
    txt = open(os.path.join(ROOT, "companion", "ch39", "expected", "l_i2_cloud.txt"), encoding="utf-8").read()
    row = {ln.split()[0]: float(ln.split()[3]) for ln in txt.splitlines()
           if len(ln.split()) == 4 and ln.split()[2] == "0.419"}
    assert row["1"] > 20 and row["0.4"] > 5
    assert row["0.02"] < 1 and row["0.005"] < 1


def test_iodine_132_transit_alone():
    lam = math.log(2) / 2.295
    lb = math.log(2) / 4.0                       # assumed half-time
    assert abs(2.80 * lb / (lb + lam) - 1.02) < 0.02


def test_one_wind_table():
    import yaml
    reg = yaml.safe_load(open(os.path.join(ROOT, "data", "register.d", "ch39.yml"), encoding="utf-8"))
    assert "class_speed_m_s" not in json.dumps(reg)
