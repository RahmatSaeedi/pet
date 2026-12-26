r"""Chapter 49 model tests (hand-checked closed forms and the published hand-over)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(49, "model")
c = load(49, "common")


def test_saturation_and_moist_air():
    A = c.AIR
    assert abs(c.psat(100.0) - 101325.0) / 101325.0 < 2e-3          # IF97 at the normal boiling point
    w = A.w_from_rh(30.0, 0.4)
    assert abs(A.rh_from_w(30.0, w) - 0.4) < 1e-12
    wb = A.wetbulb(30.0, w)
    assert 19.0 < wb < 21.0 < 30.0
    # saturated air has the wet-bulb equal to the dry-bulb
    assert abs(A.wetbulb(25.0, A.w_sat(25.0)) - 25.0) < 1e-6
    # latent heat from the saturation law is within 2 % of the NIST row near 100 C (d. lesson c2)
    S = c.data.reg("water22.nist_saturation")
    tab = (S["h_v"][2] - S["h_l"][2]) * 1e3
    assert abs(A.latent(S["T_C"][2]) / tab - 1) < 0.02


def test_merkel_quadrature_and_limits():
    A = c.AIR
    w = c.w_for_wetbulb(22.0, 32.0)
    h_in = A.h(32.0, w)
    ch = m.merkel_demand(37.2, 30.0, h_in, 1.0, 4180.0, A.h_sat, four_station=True)
    si = m.merkel_demand(37.2, 30.0, h_in, 1.0, 4180.0, A.h_sat, n=200)
    assert abs(ch / si - 1) < 5e-4
    # an air line that crosses the saturation curve is impossible: demand is infinite
    assert m.merkel_demand(37.2, 30.0, h_in, 5.0, 4180.0, A.h_sat, n=40) == float("inf")
    # the cold water cannot go below the wet-bulb
    Tc = m.cold_water(7.2, h_in, 1.0, 4180.0, A.h_sat, 0.73, 22.02, 80.0)
    assert Tc > 22.0


def test_marching_reduces_to_merkel_without_evaporation_terms():
    A = c.AIR
    w = c.w_for_wetbulb(22.0, 32.0)
    h_in = A.h(32.0, w)
    Th, G, L, Ntu = 37.2, 331.9, 331.9, 0.73
    Tm, _, _ = m.poppe_cold_for_hot(A, Th, L, G, Ntu, h_in, w, 4180.0, merkel=True)
    Tp, r, Lb = m.poppe_cold_for_hot(A, Th, L, G, Ntu, h_in, w, 4180.0, Lef=1.0)
    assert 0.0 < Tp - Tm < 1.0          # evaporation in the water balance makes the tower slightly worse
    assert 0.0 < L - Lb < 0.03 * L      # a loss of order one per cent


def test_cycles_and_eliminator():
    b = m.cycles_balance(2.0, 0.02, 5.0)
    assert abs(b["M"] - (2.0 + 0.02 + b["B"])) < 1e-12
    assert abs(b["M"] - 5.0 * (b["B"] + 0.02)) < 1e-12              # solute balance (c_m cancels)
    cap, eta1, dx = m.eliminator_capture(50e-6, 2.0, 0.03, math.pi / 2, 0.015, 3, 1000.0, 1.85e-5)
    cap_small = m.eliminator_capture(5e-6, 2.0, 0.03, math.pi / 2, 0.015, 3, 1000.0, 1.85e-5)[0]
    assert cap > cap_small and 0.0 <= cap_small < 0.1


def test_leg_and_published_handover():
    tau = m.leg_cooling_time_constant(995.0, 4180.0, 0.05, 8.0)
    assert abs(m.leg_temperature(tau, 37.0, 25.0, tau) - (25.0 + 12.0 / math.e)) < 1e-9
    with open(os.path.join(ROOT, "companion", "ch49", "expected", "handover.json"), encoding="utf-8") as fh:
        h = json.load(fh)
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        for f in ("note", "source", "retrieved"):
            assert v[f], (k, f)
    # the six Chapter 48 inlet keys are read by name, so a moved value must reach us
    with open(os.path.join(ROOT, "companion", "ch48", "expected", "handover.json"), encoding="utf-8") as fh:
        h48 = json.load(fh)
    assert abs(c.ch48("exchanger.NTU_design") - float(h48["exchanger.NTU_design"]["value"])) < 1e-15


def test_puzzle_one_cause_at_a_time():
    a = load(49, "s49_a")
    hot, cool = a.tower_cold(38.0, 0.20)[0], a.tower_cold(31.0, 0.65)[0]
    assert abs(hot - 29.30) < 0.02 and abs(cool - 32.28) < 0.02
    assert a.tower_cold(31.0, 0.20)[0] < hot              # temperature alone makes the water colder
    assert a.tower_cold(38.0, 0.65)[0] > cool             # humidity alone makes it warmer
    assert a.tower_cold(31.0, 0.39)[0] < hot < a.tower_cold(31.0, 0.42)[0]


def test_published_merkel_numbers_and_wmo_wet_bulb():
    with open(os.path.join(ROOT, "companion", "ch49", "expected", "valid.json"), encoding="utf-8") as fh:
        v = json.load(fh)
    pub = [r for r in v if r["kind"] == "published"]
    assert len(pub) == 3 and all(abs(r["diff"]) < 3e-3 for r in pub)
    assert [r for r in v if r["kind"] == "measured"][0]["diff"] < 0.9
    assert abs([r for r in v if r["kind"] == "independent"][0]["diff"]) < 0.1


def test_round_two_base_run_and_sources():
    """The ten-megawatt run carries the water numbers; the printed table and the rules of the tower test."""
    d, a, b = load(49, "s49_d"), load(49, "s49_a"), load(49, "s49_b")
    r = d.base()
    net = r["Q_water"] - r["E"] * c.CW_SEC * r["Tc"]
    assert abs(net / c.Q_DUTY - 1) < 1e-4 and abs(r["Q_air"] / r["Q_water"] - 1) < 1e-4
    assert abs(r["E"] - 3.932) < 0.005 and 0.7 < r["rh_out"] < 0.8          # the leaving air is not saturated
    assert abs(b.sat_table()[3][1] - 2645) < 1
    t = b.two_tank()
    assert abs(t["check_mean_K"] - 10) < 0.02 and 9 < t["t_sec_10K_min"] < 11
    assert abs(a.V_REF * a.dry_density(c.TDB, c.AIR.rh_from_w(c.TDB, r["w_in"])) - 331.9) < 0.1


def test_hybrid_share_falls_with_outdoor_temperature():
    ntu, cr = 1.462, 0.2465
    eps = c.m48.eff_counter(ntu, cr)
    q = [eps * 0.342 * (37.21 - T) for T in (5.0, 15.0, 25.0, 35.0)]
    assert q == sorted(q, reverse=True) and abs(q[0] - 8.0) < 0.1 and q[-1] > 0
