"""Chapter 51 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(51, "model")
EXP = os.path.join(ROOT, "companion", "ch51", "expected")


def test_orifice_hand_value():
    # 0.6 * 0.015 * sqrt(2 * 12 / 1.2) = 0.009 * sqrt(20)
    assert abs(m.orifice_Q(0.015, 12.0, 0.6, 1.2) - 0.009 * math.sqrt(20.0)) < 1e-12


def test_leak_law_scaling():
    C = m.leak_coefficient(100.0, 10.0, 0.6)
    assert abs(m.leak_Q(C, 25.0, 0.6) - 100.0 * 2.5 ** 0.6) < 1e-9


def test_mixed_room_steady_and_time_constant():
    S, V, n = 5000.0, 120.0, 12.0 / 3600.0
    assert abs(m.mixed_room(1.0e9, S, V, n) - S / (V * n)) < 1e-6 * S / (V * n)
    assert abs(m.mixed_room(1.0 / n, S, V, n) / (S / (V * n)) - (1 - math.exp(-1))) < 1e-9


def test_cascade_balances_close():
    net = {"supply_corridor_m3_s": 0.25, "extract_lab_m3_s": 0.15, "extract_cell_m3_s": 0.07,
           "A_corr_lab_m2": 0.06, "A_lab_cell_m2": 0.03, "A_corr_out_m2": 0.05,
           "A_lab_out_m2": 0.02, "A_cell_out_m2": 0.004}
    p, f, res = m.solve_cascade(net, 0.6, 1.2)
    assert max(abs(x) for x in res) < 1e-12
    assert p[0] > p[1] > p[2]
    # mass balance: what leaves through the three openings equals supply minus extract
    assert abs(f["c0"] + f["l0"] + f["h0"] - 0.03) < 1e-12


def test_checks_json_all_ok():
    d = json.load(open(os.path.join(EXP, "checks.json"), encoding="utf-8"))
    assert len(d) == 22 and all(x["ok"] for x in d)


def test_handover_schema_and_values():
    d = json.load(open(os.path.join(EXP, "handover.json"), encoding="utf-8"))
    assert len(d) == 34
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert v["note"] and v["source"] and v["retrieved"], k
    # tags are authored per value: the two figures of the class law are (c), the rest computed (m)
    assert {k for k, v in d.items() if v["tag"] == "c"} == {"clean.recalled_class_exponent", "clean.recalled_class5_at_0p5um"}
    assert all(v["tag"] == "m" for k, v in d.items() if v["tag"] != "c")
    assert abs(d["we.room_recovery_s"]["value"] - math.log(7.5e5 / (1e7 * 0.2 ** 2.08)) / (30.0 / 3600.0)) < 1e-9
    assert abs(d["we.damper_Q_n2"]["value"] - (0.003 + (1 - 0.003) * 0.017 ** 2)) < 1e-12
    assert abs(d["intest.detection_limit_counts"]["value"] - (2.71 + 4.65 * math.sqrt(6.0))) < 1e-9


def test_filter_model_shape():
    F = {"d_fibre_um": 0.8, "solidity": 0.05, "thickness_mm": 0.4, "face_velocity_cm_s": 2.5, "T_K": 293.15,
         "mean_free_path_um": 0.066, "particle_density_kg_m3": 1000.0}
    # the middle size passes most easily, and half the thickness gives the square root of the penetration
    assert m.filter_P(0.2, F) > m.filter_P(0.1, F) and m.filter_P(0.2, F) > m.filter_P(0.5, F)
    assert abs(m.filter_P(0.2, dict(F, thickness_mm=0.2)) - math.sqrt(m.filter_P(0.2, F))) < 1e-12


def test_random_sets_margin_always_shrinks():
    V = json.load(open(os.path.join(EXP, "valid.json"), encoding="utf-8"))
    for x in (10, 25, 50):                    # robust: smaller margin, weaker cell fan; not robust: the reversal itself
        assert V[f"rnd{x}_shrink"] == V[f"rnd{x}_less"] == 100.0
        assert 40 < V[f"rnd{x}_rev"] < 95
    assert V["T3_ph"] > 0                     # the shared duct alone puts the cell above the outside pressure


def test_puzzle_needs_both_causes_with_these_numbers():
    V = json.load(open(os.path.join(EXP, "valid.json"), encoding="utf-8"))
    # lab to cell: negative only when the new fan draws from the laboratory AND shares the duct
    assert V["T1_lh"] < 0 < min(V["T0_lh"], V["T2_lh"], V["T3_lh"])
    assert abs(V["pz_share"] - 0.629) < 0.001
