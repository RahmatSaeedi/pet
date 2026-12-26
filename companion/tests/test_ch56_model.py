"""Chapter 56 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(56, "model")


def test_free_air_and_capacity():
    assert abs(m.free_air_per_stroke_L(1.0, 7.0, 101325.0) - (7e5 + 101325.0) / 101325.0) < 1e-12
    assert abs(m.capacity_from_use(80.0, 0.2, 0.25) - 125.0) < 1e-12
    assert abs(m.capacity_uplift(80.0, 0.2, 0.25) - 120.0) < 1e-12


def test_receiver_and_cycle():
    t = m.receiver_time_s(1.0, 7.0, 6.0, 6000.0, 101325.0)
    assert abs(t - 1e5 / 101325.0 / 0.1) < 1e-9
    tmin = m.cycle_time_s(1.0, 1.0, 600.0, 300.0, 101325.0)
    assert abs(tmin - 4 * 1.0 * 1e5 / 101325.0 / (600.0 / 60000.0)) < 1e-9
    assert m.cycle_time_s(1.0, 1.0, 600.0, 100.0, 101325.0) > tmin


def test_unavailability_beta():
    assert abs(m.unavailability_two(0.05, 0.0) - 0.0025) < 1e-15
    assert m.unavailability_two(0.05, 0.1) > 2.5 * 0.0025


def test_transit_closed_form_vs_rk4():
    M, F0, k, L = 0.0664, 16.68, 0.01723, 60.0
    assert abs(m.transit_time(M, F0, k, L) - m.transit_time_rk4(M, F0, k, L, 1e-3)) < 1e-5
    vss, tau = m.transit_params(M, F0, k)
    assert abs(m.transit_time(M, F0, k, L) - (L / vss + tau * math.log(2.0))) < 1e-6


def test_choked_flux_and_critical_ratio():
    assert abs(m.critical_ratio(1.4) - 0.5283) < 1e-4
    assert abs(m.critical_ratio(1.667) - 0.4871) < 1e-3


def test_purge_and_room():
    assert abs(m.purge_flow(1.0, 1.0, math.log(10.0)) - 0.1) < 1e-12
    assert abs(m.purge_cycles(1.0, 2.0, 3) - 0.125) < 1e-15
    assert abs(m.room_o2_steady(0.2, 1.0, 1.0) - 0.1) < 1e-15
    assert abs(m.room_o2_time(0.2, 1.0, 1.0, 10.0, 1e9) - 0.1) < 1e-9


def test_snatch_and_water():
    assert abs(m.slack_factor(0.0, 0.005) - 2.0) < 1e-15
    assert abs(m.snatch_factor(0.0, 9.81, 0.005) - 1.0) < 1e-15
    k, vt = m.water_params(9000.0, 3.696, 2.64, 1.0, 1000.0, 9.80665)
    assert abs(m.speed_in_water(5.0, k, vt, 1e6) - vt) < 1e-9       # far below: terminal
    assert abs(m.speed_in_water(5.0, k, vt, 0.0) - 5.0) < 1e-12


def test_hole_and_weekend():
    # sonic flow: volume of free air scales with area and with upstream absolute pressure
    a = m.hole_free_flow(8e5, 1.0, 0.8, 293.15, 0.02896, 1.4, 8.314462618, 101325.0)
    b = m.hole_free_flow(4e5, 3.0, 0.8, 293.15, 0.02896, 1.4, 8.314462618, 101325.0)
    assert abs(b / a - 4.5) < 1e-12
    assert abs(a * 6e4 - 59.0) < 0.6
    # an exponential decay: one e-fold takes V p1/(p_ref q1)
    t = m.empty_time_s(1.4, math.e * 1e5, 1e5, 1e-3, 101325.0)
    assert abs(t - 1.4 * math.e * 1e5 / 101325.0 / 1e-3) < 1e-6 * t


def test_puzzle_answer_needs_both():
    v = json.load(open(os.path.join(ROOT, "companion", "ch56", "expected", "valid.json"), encoding="utf-8"))
    g = lambda k: v[k]["value"] if isinstance(v[k], dict) else v[k]
    assert g("pz0_t") < 61.0 < min(g("pz1_t"), g("pz2_t"), g("pz3_t"))


def test_classify():
    assert m.classify(3.0, 5.0, 100.0) == "A"
    assert m.classify(50.0, 5.0, 100.0) == "B"
    assert m.classify(500.0, 5.0, 100.0) == "C"


def test_handover_schema():
    path = os.path.join(ROOT, "companion", "ch56", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"] and v["tag"] == "m"


def _published():
    v = json.load(open(os.path.join(ROOT, "companion", "ch56", "expected", "valid.json"), encoding="utf-8"))
    return lambda k: v[k]["value"] if isinstance(v[k], dict) else v[k]


def test_puzzle_added_causes():
    g = _published()
    # water over the drain delays the closing but does not save Monday; cooling alone never closes it
    assert g("pz0_t") < g("pz4_t") < 61.0
    assert g("pz6_t") > 1e6
    # Monday refill by hand: V (7 - p_Monday) / p_a over the capacity
    assert abs(g("pz_refill") - 1400 * 3.1 / 1.01325 / 200.5) < 0.6
    # the coefficient at which both flows last exactly the weekend: t goes with 1/Cd
    assert abs(g("pz_cd") - 0.8 * g("pz0_t") / 61.0) < 0.005


def test_random_shares_conditioned():
    g = _published()
    for w in (10, 25, 50):
        for k in ("pair", "hole", "blind"):
            assert 0 <= g(f"rnd{w}_c_{k}") <= 100
        assert g(f"rnd{w}_c_pair") <= g(f"rnd{w}_c_hole")


def test_leak_shortens_the_ride_through():
    d = json.load(open(os.path.join(ROOT, "companion", "ch56", "expected", "handover.json"), encoding="utf-8"))
    a, b = d["air.ride_through_s"]["value"], d["air.ride_through_with_leak_s"]["value"]
    assert b < a and abs(a / b - (70.56 + 40.1) / 70.56) < 0.01
