"""Chapter 60 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(60, "model")


def test_slot_and_floor():
    s = m.slot_min(20.0, 25.0)
    assert s == 45.0
    assert abs(m.patients_per_scanner_day(8.0, 0.85, s) - 408.0 / 45.0) < 1e-12
    assert abs(m.booked_for_scanned(9.0, 0.05) - 9.0 / 0.95) < 1e-12


def test_little_and_erlang():
    assert abs(m.littles_L(2.0, 1.5) - 3.0) < 1e-15
    assert abs(m.erlang_b(3.0, 1) - 0.75) < 1e-15
    assert abs(m.erlang_b(3.0, 2) - 9.0 / 17.0) < 1e-15
    assert abs(m.erlang_b(8.0, 8) - 0.2355702611236819) < 1e-12


def test_peak_concurrent_half_open():
    starts = [i * 45.0 for i in range(10)]
    assert m.peak_concurrent(starts, 90.0) == 2
    assert m.peak_concurrent(starts, 90.1) == 3


def test_route_and_area():
    xy = {"a": (0, 0), "b": (8, 6), "c": (8, 14)}
    assert m.route_length(xy, ["a", "b", "c"]) == 22
    assert abs(m.gross_area(100.0, 1.4) - 140.0) < 1e-12


def test_staff_and_hinge():
    seats, people = m.fte_required(24.0, 8.0, 0.75, 250.0, 220.0, 0.0)
    assert abs(seats - 4.0) < 1e-12
    assert abs(people - 4.0 * 250.0 / 220.0) < 1e-12
    fv, fh = m.hinge_load(100.0, 1.0, 1.0)
    assert abs(fv - 100.0 * 9.80665 / 2.0) < 1e-9
    assert abs(fh - 100.0 * 9.80665 * 0.5) < 1e-9


def test_heat_and_ups():
    q = m.airflow_for_heat(6.0, 5.0, 1.0, 1000.0)
    assert abs(q - 1.2) < 1e-12
    assert abs(m.ach(1.0, 3600.0) - 1.0) < 1e-12
    assert abs(m.ups_energy_kWh(6.0, 30.0, 1.0, 1.0) - 3.0) < 1e-12


def test_handover_schema():
    path = os.path.join(ROOT, "companion", "ch60", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert d
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k


def test_erlang_c_two_places_and_wait():
    # a = 1, c = 2: states 1, 1, 1/2, then a tail; C = 1/3; mean wait = C h / (c - a) = h / 3
    assert abs(m.erlang_c(1.0, 2) - 1.0 / 3.0) < 1e-15
    assert abs(m.erlang_c_wait(1.0, 2, 6.0) - 2.0) < 1e-12
    assert abs(m.erlang_c(0.5, 1) - 0.5) < 1e-15          # one place: C = a


def test_two_with_common_cause():
    b, o, z = m.two_with_common(0.0, 0.1, 0.0)
    assert abs(b - 0.81) < 1e-12 and abs(o - 0.18) < 1e-12 and abs(z - 0.01) < 1e-12
    b, o, z = m.two_with_common(0.01, 0.1, 0.1)
    assert abs(b + o + z - 1.0) < 1e-12 and z > 0.01


def test_one_pass_day_equals_event_list():
    import numpy as np
    f, c = load(60, "fastday"), load(60, "common")
    P = c.base_params()
    d = f.days(P, 4, 5, 60)
    for k in range(5):
        s = m.simulate_day(P, m.draw_day(P, np.random.default_rng([60, k])), 4)
        assert np.allclose(np.sort(s["waits"]), np.sort(d["wait"][k][d["came"][k]]), atol=1e-9)


def test_hand_day():
    x = load(60, "l_extra")
    assert [r[0] for r in x.by_hand({2: 10.0}) if r[4] > 1e-9] == [6, 8, 10, 12, 14, 16, 18]
    assert not [r for r in x.by_hand({}) if r[4] > 1e-9]
    assert not [r for r in x.by_hand({2: 10.0}, rooms=5) if r[4] > 1e-9]


def test_free_minutes_and_filled_timetable():
    z = load(60, "puzzle")
    P = z.params()
    assert abs(z.gap(P, 4) - 2.0) < 1e-12 and abs(z.gap(P, 5) - 24.5) < 1e-12
    Q = z.filled(P)
    assert Q["interval"] == 35.0 and Q["n_per_scanner"] == 11


def test_one_more_room_makes_nobody_wait_longer():
    import numpy as np
    f, c = load(60, "fastday"), load(60, "common")
    P = c.base_params()
    w = [np.nan_to_num(f.days(P, k, 300, (60, 1))["wait"]) for k in (4, 5)]
    assert (w[1] <= w[0] + 1e-9).all()
    fast = np.nan_to_num(f.days({**P, "acq": 10.0}, 4, 300, (60, 1))["wait"])
    assert (fast <= w[0] + 1e-9).all()


def test_shared_stretch_counts_once():
    x = load(60, "l_extra")
    xy = {"a": (0, 0), "b": (10, 0), "c": (4, 0), "d": (8, 0)}
    assert x.shared_once(xy, ["c", "d"], ["a", "b", "a"]) == 4
