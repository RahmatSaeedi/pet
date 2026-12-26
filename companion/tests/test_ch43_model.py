"""Chapter 43 model tests (hand-checked closed forms and the hand-over schema)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(43, "model")


def test_orifice_flow_by_hand():
    v, q = m.door_flow(12.5, area=2.0, cd=0.6, rho=1.2)
    assert abs(v - math.sqrt(2 * 12.5 / 1.2)) < 1e-12
    assert abs(q - 0.6 * 2.0 * v) < 1e-12


def test_overlap_formula():
    # 10/h and 6/h, 36 s and 72 s: 10*6*108/3600 = 1.8
    assert abs(m.overlaps_per_hour(10.0, 36.0, 6.0, 72.0) - 1.8) < 1e-12


def test_loop_closure_boundary():
    ok, _, _ = m.cascade_ranges(12.5)[0], None, None
    assert ok
    assert not m.cascade_ranges(13.0)[0]


def test_inverse_square_radius():
    r1 = m.boundary_radius(6.0, 0.0, d1=13.436)
    r4 = m.boundary_radius(6.0, 0.0, d1=4 * 13.436)
    assert abs(r4 / r1 - 2.0) < 1e-12


def test_all_assignments_count_and_mirror_pair():
    perms, tot = m.all_costs()
    assert len(tot) == math.factorial(9)
    assert int((abs(tot - tot.min()) < 1e-9).sum()) == 2


def test_breakeven_is_ratio():
    prem, saving, p = m.breakeven_probability(8.0)
    assert abs(p - prem / saving) < 1e-15 and 0 < p < 1


def test_handover_six_fields_and_tags():
    p = os.path.join(ROOT, "companion", "ch43", "expected", "handover.json")
    h = json.load(open(p, encoding="utf-8"))
    assert len(h) >= 20
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert v["tag"] == "m", k          # every published value is computed
    assert "gamma.F18.air_kerma_rate_constant" not in h   # Chapter 32 owns Gamma
    assert not any(k.startswith("gammaK") or k.startswith("gamma.") for k in h)


def _dept():
    return load(43, "dept")


def test_department_four_plans():
    d = _dept()
    want = {"RHK/WSU": (1632, 5, 9), "RHW/KSU": (1568, 0, 0), "RUK/WSH": (1200, 5, 9), "RUW/KSH": (1136, 0, 0)}
    for text, w in want.items():
        p = d.plan(text)
        assert (d.walk(p), d.ncross(p), d.bag_passes(p)) == w, text
    assert d.name(d.A) == "RHK/WSU" and d.name(d.B) == "RUW/KSH"


def test_each_swap_alone_does_one_thing():
    """The two causes of the summary, one input changed at a time: every staff
    trip count halved or doubled, and two corridor widths."""
    d = _dept()
    uh, wk = d.swap(d.A, "UH"), d.swap(d.A, "WK")
    cases = [({**d.STAFF, k: f * v}, {}) for k, v in d.STAFF.items() for f in (0.5, 2.0)]
    cases += [(d.STAFF, {"cw": w}) for w in (2.0, 8.0)]
    for trips, kw in cases:
        base = d.walk(d.A, trips, **kw)
        a, b = base - d.walk(uh, trips, **kw), base - d.walk(wk, trips, **kw)
        assert a > b > 0
    assert d.ncross(uh) == d.ncross(d.A) and d.ncross(wk) == 0


def test_shortest_department_plans():
    d = _dept()
    w = [(d.walk(p), d.ncross(p)) for p in d.all_plans()]
    low = min(w)[0]
    assert len(w) == 720 and low == 992
    n = [c for v, c in w if v == low]
    assert len(n) == 20 and min(n) == 0 and max(n) == 6
    assert sum(v < 1136 for v, _ in w) == 52


def test_crossings_when_routes_change():
    """Table of the summary: first plan, waste swap, uptake swap, both."""
    d = _dept()
    P = [d.A, d.swap(d.A, "WK"), d.swap(d.A, "UH"), d.B]
    back = {("E", "R"): 18, ("R", "U"): 18, ("U", "S"): 18, ("S", "R"): 18, ("R", "E"): 18}
    east = {("E", "R"): 18, ("R", "U"): 18, ("U", "S"): 18, ("S", "V"): 18}
    want = [((back, d.BAG), (5, 0, 5, 0)), ((east, d.BAG), (3, 1, 3, 1)),
            ((d.PAT, {**d.BAG, ("S", "W"): 1}), (5, 1, 5, 0)),
            ((d.PAT, {**d.BAG, ("R", "W"): 1}), (6, 0, 6, 1)),
            ((d.PAT, {**d.BAG, ("K", "W"): 1}), (7, 2, 7, 2))]
    for (pat, bag), w in want:
        assert tuple(d.ncross(p, pat, bag) for p in P) == w


def test_late_option_lag_and_closure():
    """Prepared beats late in the middle scenario when both buy in the same
    year, even with the closure removed; with the lag it does not."""
    prov = m.option_npv("provision", "base")[0]
    for lag, sign in ((0, 1), (1, -1)):
        t, parts = m.option_npv("retrofit", "base", lag=lag)
        assert sign * (t - parts["disruption"] - prov) > 0
