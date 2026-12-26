"""Chapter 72: formulas against hand calculations, the puzzle, Chapter 65's network, the hand-over schema."""
import json
import math
import os

import pytest

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(72, "model")
T = 109.77
EXP = os.path.join(ROOT, "companion", "ch72", "expected")


def test_shares_hand():
    assert m.total(2, 100, 100) == pytest.approx(3)                   # one half-life apart: 1 + 2
    q = m.share(1, 30, T)
    assert m.total(8, 30, T) == pytest.approx((q ** 8 - 1) / (q - 1))  # Chapter 61's sum


def test_puzzle():
    assert m.served(8, 30, T, 8) == 5
    assert m.walk(2000, [250] * 8, 30, T) == (5, pytest.approx(41.9, abs=0.05))
    lo, hi = m.interval_range(5, 8, T)
    assert m.served(8, lo + .01, T, 8) == 5 == m.served(8, hi - .01, T, 8)
    assert m.served(8, lo - .01, T, 8) == 6 and m.served(8, hi + .01, T, 8) == 4


def test_never_all():
    for half in (1.0, 20.4, 110, 1e5):
        for n in (2, 5, 20):
            assert m.served(n, 1.0, half, n) < n


def test_owners():
    for a in (0, .3, .5, .9, 1):
        for b in (0, .3, .5, 1):
            p = m.owners(a, b)
            assert sum(p) == pytest.approx(1)
            assert p[1] == pytest.approx(.5 - 2 * (a - .5) * (b - .5))


def test_minimum_and_people():
    assert m.scanned([20] * 9 + [0], [18] * 10) == 162
    d = [4, 7, 10, 10, 3, 3]
    assert m.backlog(d, 6) == [0, 1, 5, 9, 6, 3, 0]
    assert m.crew_bound(d, 6) == pytest.approx(6.5)


def test_growth_equal_to_contingency():
    assert m.conf(0, 23.8) == .5
    assert m.conf(20, 20 / m.Phiinv(.8)) == pytest.approx(.8)


def test_posterior():
    assert m.posterior(.1, 1, 1) == pytest.approx(.1)
    assert m.posterior(.1, .5, .5) == pytest.approx(.1)
    assert m.posterior(.5, .5) == pytest.approx(1 / 3)
    assert m.n_eff(4, 1) == 1 and m.n_eff(4, 0) == 4


def test_network_of_chapter_65_has_not_moved():
    """Example 3 and two hand-over keys rest on 140, 116, 116 days.  If this fails, Chapter 65 has changed: rewrite
    exm-ch72-we3 and the key commission.delay_one_test_crew."""
    m65, c65 = load(65, "model"), load(65, "common")
    t = c65.system_tasks()
    crew = {x[0] for x in t if x[0].startswith("test_") or x[0] == "itest"}
    assert [m65.list_schedule(t, k, crew_names=crew)[0] for k in (1, 2, 3)] == [140, 116, 116]


def test_printed_limits_lie_inside():
    lo, hi = m.interval_range(5, 8, T)
    for x in (math.ceil(lo), math.floor(hi)):
        assert m.served(8, x, T, 8) == 5
    for h in (math.ceil(30 * T / hi), math.floor(30 * T / lo)):
        assert m.served(8, 30, h, 8) == 5
    for a in (math.ceil(250 * m.total(5, 30, T)), math.floor(250 * m.total(6, 30, T))):
        assert m.served(a / 250, 30, T, 8) == 5


def test_checks_agree():
    for x in json.load(open(os.path.join(EXP, "checks.json"), encoding="utf-8"))["rows"]:
        assert abs(x["a"] - x["b"]) <= (3.5 * x["se"] if x["n"] else 1e-9), x["key"]


def test_handover():
    d = json.load(open(os.path.join(EXP, "handover.json"), encoding="utf-8"))
    for k, e in d.items():
        assert set(e) == {"value", "unit", "note", "tag", "source", "retrieved"} and all(str(v) for v in e.values()), k
        assert e["tag"] == "m" and math.isfinite(e["value"])
    assert d["supply.full_patients_sheet_2000_MBq"]["value"] == 5
