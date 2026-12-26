"""Chapter 57 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(57, "model")


def test_transmission_and_thickness_roundtrip():
    kept = [(0.4, 0.7), (0.7, 0.3)]
    mu = lambda E: 1.0 + E
    T = m.transmission(kept, mu, 2.0)
    assert abs(T - (0.7 * math.exp(-1.4 * 2) + 0.3 * math.exp(-1.7 * 2))) < 1e-15
    assert abs(m.thickness_for(T, kept, mu) - 2.0) < 1e-9


def test_kerma_and_required_T():
    assert abs(m.kerma_rate(100.0, 0.5, 2.0) - 12.5) < 1e-12
    assert abs(m.required_T(10.0, 100.0, 0.5, 2.0) - 0.8) < 1e-12


def test_clear_angle_and_wall_path():
    assert abs(m.theta_clear_deg(30.0, 100.0) - math.degrees(math.atan(0.6))) < 1e-12
    assert m.min_wall_path_cm(30.0, 100.0, 20.0) == 0.0 or m.min_wall_path_cm(30.0, 100.0, 20.0) >= 0.0
    assert abs(m.min_wall_path_cm(30.0, 100.0, 60.0) - (100.0 / 0.5 - 60.0 / math.sin(math.radians(60.0))) / 10.0) < 1e-12


def test_decay_closed_form_vs_rk4():
    k, n = 5.0e-3, 0.65
    assert abs(m.decay_time_to(100.0, 50.0, k, n) - m.decay_time_rk4(100.0, 50.0, k, n, 0.05)) < 1e-4


def test_n_equal_one_is_exponential():
    k = 4.0e-3
    assert abs(m.decay_time_to(100.0, 50.0, k, 1.0) - math.log(2.0) / k) < 1e-9


def test_disc_expansion_limit():
    x = 1e-6
    R = math.sqrt(x)
    assert abs(m.disc_over_point(R, 1.0) - (1 - x / 2)) < 1e-12


def test_erlang_c_single_server_is_rho():
    assert abs(m.erlang_c(1, 0.6) - 0.6) < 1e-15
    assert abs(m.mean_wait(1, 0.6, 0.5) - 3.0) < 1e-12


def test_availability_and_spares():
    a = m.avail(100.0, 1.0)
    assert abs(a - 100.0 / 101.0) < 1e-15
    assert abs(m.prob_at_least(1, 2, 0.9) - 0.99) < 1e-15
    assert abs(m.series_availability([0.9, 0.9]) - 0.81) < 1e-15


def test_poisson_and_wait_time():
    assert abs(m.poisson_none(0.08, 3.0) - math.exp(-0.24)) < 1e-15
    assert abs(m.wait_time_h(8.0, 1.0, 3600.0) - 3.0) < 1e-12


def test_handover_schema():
    path = os.path.join(ROOT, "companion", "ch57", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"] and v["tag"] == "m"


def test_taper_recovers_field_only_at_the_view_angle():
    W, t, e = 0.6, 0.0561, 0.5
    plain = m.window_view_half_angle_deg(W, t, e)
    full = math.degrees(math.atan(W / (2 * e)))
    assert plain < m.tapered_half_angle_deg(W, t, e, 8.0) < full
    assert abs(m.tapered_half_angle_deg(W, t, e, full) - full) < 1e-9


def _puzzle():
    return load(57, "puzzle")


def test_puzzle_answer_depends_on_the_line_not_on_the_wall():
    pz = _puzzle()
    q = dict(pz.P0)
    front = lambda p: pz.body(p, p["o"], p["zf"])[0]
    desk = lambda p: pz.body(p, p["xd"], p["zd"])[0]
    assert desk(q) > 20 * front(q)
    thick = {**q, "w": 2 * q["w"]}
    assert desk(thick) > 0.95 * desk(q) and front(thick) < front(q) / 20


def test_open_hole_has_no_lead_on_the_open_ray():
    pz = _puzzle()
    q = pz.P0
    assert pz.lead_path(q, q["xd"], q["zd"]) < 1e-12
    assert pz.lead_path(q, q["o"], q["zf"]) > q["w"]


def test_scatter_makes_every_wall_thicker():
    wall_scatter = load(57, "wall_scatter")
    for nn, v in wall_scatter.walls().items():
        assert v["scatter"] > v["narrow"], nn


def test_mean_over_the_body_and_the_wall():
    pz = _puzzle()
    q = dict(pz.P0)
    f, d = pz.pair(q)
    assert 14 < d / f < 20
    f2, d2 = pz.pair({**q, "w": 2 * q["w"]})
    assert d2 < d / 3 and f2 < f / 20                    # a thick wall narrows the strip, it does not dim it
    f3, d3 = pz.pair({**q, "w": 0.008})
    assert f3 > d3                                        # behind a thin wall the order turns over


def test_printed_buildup_table_gives_nearly_the_same_wall():
    d57, ws = load(57, "data57"), load(57, "wall_scatter")
    for nn in ("I-131", "F-18"):
        assert abs(d57.wall(nn) - ws.walls()[nn]["scatter"]) < 1.0
