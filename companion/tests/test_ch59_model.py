"""Chapter 59 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(59, "model")


def test_wall_box_geometry():
    A, B, H = m.outer_dims((6.0, 5.0, 3.0), 2.0, 1.5, 1.0)
    assert (A, B, H) == (10.0, 9.0, 5.5)
    assert abs(m.concrete_volume((6.0, 5.0, 3.0), 2.0, 1.5, 1.0) - (10 * 9 * 5.5 - 90.0)) < 1e-12


def test_air_balance_and_survival():
    lam, lv = 1.0e-4, 5.0e-4
    assert abs(m.air_steady_activity(1.0, lam, lv) - lam / (lam + lv)) < 1e-15
    assert abs(m.survive_plug(1.0, 0.0) - 1.0) < 1e-15
    x = 0.7
    assert m.survive_plug(x, 1.0) < m.survive_tanks(x, 1.0, 2) < m.survive_mixed(x, 1.0)


def test_threshold_and_water_flow():
    assert abs(m.threshold_nxn(-10.0, 10.0) - 11.0) < 1e-12
    assert abs(m.water_flow_L_min(41.8, 10.0, 4180.0, 1000.0) - 60.0) < 1e-9


def test_pfd_and_line_limits():
    assert abs(m.pfd_1oo2(1e-3, 0.0) - 1e-6) < 1e-18
    assert abs(m.pfd_1oo2(1e-3, 0.1) - (1e-4 + 8.1e-7)) < 1e-15
    g, aL = 0.1, 1000.0
    far = m.line_dose_rate(g, aL, 0.01, 10.0)
    assert abs(far / m.point_limit(g, aL * 0.01, 10.0) - 1.0) < 1e-6


def test_corner_and_depth():
    assert abs(m.corner_max_length(1.0, 1.0) - 2 ** 1.5) < 1e-12
    assert abs(m.corner_max_length_width(1.2, 1.2, 0.5) - (2 * math.sqrt(2) * 1.2 - 1.0)) < 1e-6
    assert abs(m.removal_depth_cm(math.e, 1.0, 15.0) - 15.0) < 1e-12
    assert abs(m.share_fraction_in_layer(15.0, 15.0) - (1 - math.exp(-1))) < 1e-15


def test_handover_schema():
    path = os.path.join(ROOT, "companion", "ch59", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert d
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k


def test_doubling_law():
    """The law of the puzzle: after twice the run a store holds 1 + exp(-kT) times as much; between 1 and 2."""
    k, T = 9.387e-4, 7200.0
    assert abs(m.air_build_atoms(1.0, 0.0, k, 2 * T) / m.air_build_atoms(1.0, 0.0, k, T) - m.doubling(k * T)) < 1e-12
    assert abs(m.doubling(0.0) - 2.0) < 1e-15 and abs(m.doubling(50.0) - 1.0) < 1e-15


def test_puzzle_order():
    path = os.path.join(ROOT, "companion", "ch59", "expected", "v_puzzle.json")
    d = json.load(open(path, encoding="utf-8"))
    ar, f = d["ar2"] / d["ar1"], d["f2"] / d["f1"]
    assert 1.0 < ar < 1.01 < 1.4 < f < 1.5 < d["co2"] / d["co1"] <= 2.0
    assert 8.5 < d["wall2"] - d["wall1"] < 9.7
    assert abs(d["cause.fan off"][0] - f) < 0.002                    # the two half-lives are the same: only the fan differs
    for w in (10, 25, 50):
        assert d[f"rand{w}"]["order"] == d[f"rand{w}"]["n"]


def test_two_group_wall_closes_with_the_room():
    path = os.path.join(ROOT, "companion", "ch59", "expected", "v_conc.json")
    d = json.load(open(path, encoding="utf-8"))
    assert abs(d["with the slow neutrons of the room"]["face"] - 1.0) < 1e-3
    assert 3.0 < d["no slow neutrons from the room"]["xpeak"] < 10.0


def _v(name):
    return json.load(open(os.path.join(ROOT, "companion", "ch59", "expected", name), encoding="utf-8"))


def test_sum_rule_counts_the_nuclide_below_its_reference():
    b = _v("v_conc.json")["sum.base flux"]
    assert b["co"] < 1.0 < b["eu"]
    assert abs(b["depth"] - 15.0 * math.log(b["co"] + b["eu"])) < 1e-9
    assert b["depth"] > 15.0 * math.log(b["eu"]) + 5.0
    assert abs(_v("handover.json")["decom.removal_depth_ordinary_no_wait_envelope_cm"]["value"] - b["depth"]) < 1e-9
    t = _v("v_conc.json")["sum.flux x 2"]
    assert abs(t["depth"] - b["depth"] - 15.0 * math.log(2.0)) < 1e-9


def test_published_spectrum_is_softer_in_the_tail_only():
    w = _v("v_water.json")
    for k in ("FLUKA", "MCNP6"):
        assert 0.7e-3 < w["spectra"][k]["above5"] < 0.8e-3            # the main reaction: 0.76e-3
        assert 0.05 < w["spectra"][k]["rel"] < 0.4                     # nitrogen-16 against the main-reaction spectrum
    assert w["AfL"] < w["Af"] < w["AfM"]


def test_random_cases_have_a_test_that_can_fail():
    d = _v("v_puzzle.json")
    assert d["rand25"]["less"] == d["rand25"]["n"] and d["rand50"]["less"] < d["rand50"]["n"]
    assert 1.9 < d["co.half"]["1 d"] < d["co.half"]["1 a"] < 2.0 and abs(d["co.half"]["Ar-41"] - 1.468) < 1e-3


def test_photon_run_lies_between_slab_and_infinite_medium():
    n, p = _v("v_line.json")["need"], _v("v_photon.json")
    for k in ("nothing under the plug", "concrete under the plug"):
        assert n["slab"] < p[k]["x100"] < n["infinite"] and p[k]["e100"] < 0.2
