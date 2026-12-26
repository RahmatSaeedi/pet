"""Chapter 58 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(58, "model")


def test_decay_clock():
    lam = m.lam_per_min(6586.2)
    assert abs(m.surv(10.0, lam) - math.exp(-10.0 * lam)) < 1e-15
    assert m.minute_cost(lam) < lam
    assert abs(m.time_to_fraction(0.5, lam) - math.log(2) / lam) < 1e-9


def test_chain_adds_times():
    lam = 0.01
    rows = m.chain([5.0, 10.0], lam)
    assert abs(rows[-1][2] - m.surv(15.0, lam)) < 1e-12
    assert abs(m.eob_activity_needed(100.0, 15.0, lam, 0.5) - 100.0 / 0.5 / m.surv(15.0, lam)) < 1e-9


def test_probability_forms():
    assert abs(m.p_any(14, 0.002) - (1 - 0.998 ** 14)) < 1e-15
    assert abs(m.zero_failure_bound(59, 0.05) - (1 - 0.05 ** (1 / 59))) < 1e-15
    assert m.runs_for_bound(0.05, 0.05) == 59
    assert abs(m.p_detect_poisson(0.5, 2.0) - (1 - math.exp(-1.0))) < 1e-15
    assert abs(m.volume_for_detection(1.0, 0.95) - (-math.log(0.05))) < 1e-12


def test_cleaning_and_filter():
    assert abs(m.level_before_clean(20.0, 8.0, 2.0) - 160.0 / 0.99) < 1e-9
    assert abs(m.survivors_mean(50.0, 10.0, 5.0) - 5e-3) < 1e-15


def test_isolator_sqrt_scaling():
    p, V, t = 101575.0, 0.6, 600.0
    dp_small, dp_big = 0.5, 34.65
    d1 = m.hole_diameter(m.leak_equivalent_of_dp(dp_small, p, V, t), 250.0, 0.6, 1.2)
    d2 = m.hole_diameter(m.leak_equivalent_of_dp(dp_big, p, V, t), 250.0, 0.6, 1.2)
    assert abs(d2 / d1 - math.sqrt(dp_big / dp_small)) < 1e-9


def test_trace_matrix():
    tr = [[1, 0], [0, 0], [0, 1]]
    cov, orph = m.coverage(tr)
    assert cov == [0, 2] and orph == []
    assert m.impact(tr, [2]) == [1]


def test_schedule_bounds():
    tasks = {"sample": ("op", 3.0, 0.0, []), "b": ("op", 4.0, 0.0, ["sample"]), "c": ("chrom", 10.0, 0.0, ["b"])}
    cp, _ = m.critical_path(tasks)
    assert cp == 17.0
    mk = max(e for _, e in m.list_schedule(tasks, {"op": 1, "chrom": 1}).values())
    assert mk >= cp
    best, _ = m.best_single_operator(tasks)
    assert best == mk == 17.0


def test_breakeven_and_dispense():
    lam = 0.0063
    ps = m.breakeven_p(lam, 15.0, 0.95, 100.0)
    assert abs(m.wait_cost(lam, 15.0) - ps * 0.95 * 100.0) < 1e-12
    v = m.withdrawal_volumes(3000.0, 6.0, 150.0, lam, 15.0, 4, 8.0)
    assert abs(v[3] / v[0] - math.exp(3 * lam * 15.0)) < 1e-12


def test_pressure_levels():
    rooms = ["a", "b", "c"]
    edges = [("a", "b", "R1"), ("b", "c", "R1")]
    assert m.pressure_levels(rooms, edges) == {"a": 2, "b": 1, "c": 0}
    assert m.pressure_levels(rooms, edges + [("c", "a", "R2")]) is None
    assert m.conflicts([("a", "b", "R1"), ("b", "a", "R2")]) == [("a", "b")]


def test_handover_schema():
    p = os.path.join(ROOT, "companion", "ch58", "expected", "handover.json")
    d = json.load(open(p, encoding="utf-8"))
    assert len(d) >= 20
    for k, e in d.items():
        assert set(e) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert e["tag"] in ("a", "b", "c", "m")
        assert e["note"] and e["source"] and e["retrieved"], k
