"""Chapter 70: the chain by hand, the reading by name, the stored reruns, the hand-over schema."""
import json
import math
import os

import pytest

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(70, "model")
c = load(70, "common")
EXP = os.path.join(ROOT, "companion", "ch70", "expected")
P = dict(flow_m3_s=2.0, dp_Pa=1000.0, eff=.5, other_kW=16.0, hours=96.0, fuel_L_per_kWh=.25, tank_L=500.0)


def js(name):
    with open(os.path.join(EXP, name), encoding="utf-8") as fh:
        return json.load(fh)


def test_hand_chain():
    a, b = m.chain(P), m.chain(P, 1.1)
    assert (a["fan"], a["total"], a["need"], a["left"]) == pytest.approx((4, 20, 480, 20))
    assert b["fan"] == pytest.approx(4 * 1.331) and b["left"] == pytest.approx(-11.776)
    assert m.elasticity(lambda k: m.chain(P, k)["left"]) == pytest.approx(-14.4)


def test_beam_time():
    assert m.minutes(.5, 1, 20) == pytest.approx(20)
    assert m.minutes_elasticity(1e-6) == pytest.approx(1, abs=1e-5)
    assert m.minutes_elasticity(.4) == pytest.approx(m.elasticity(lambda k: m.minutes(.4 * k, 1, 1)))


def test_capture_and_pairs():
    r = m.capture(18, 15, 10)
    assert (r["seen"], r["lp"], r["left"]) == (23, 27, 4)
    assert m.equal_pairs(100, 2) == pytest.approx(55)


def test_gini():
    assert m.gini([3, 3, 3]) == 0
    assert m.gini([0, 0, 0, 8]) == pytest.approx(1 - 1 / 4)
    x = [4, 1, 7, 0, 2]
    assert m.gini(x) == pytest.approx(m.gini_sorted(x))


def test_reach():
    e = [("a", "b"), ("b", "c"), ("x", "c")]
    assert m.reach(e, "a") == ["b", "c"] and m.reach(e, "c") == []


def test_missing_name_stops():
    with pytest.raises(KeyError):
        c.pick(31, "ds4_prod", "no such line")
    with pytest.raises(KeyError):
        c.ho(35, "no.such.key")


def test_present_values_are_those_of_the_reruns():
    assert js("rerun.json")["before"] == c.all_values()


def test_puzzle():
    J = js("rerun.json")
    b, a = J["before"], J["activity_all"]["after"]
    moved = [k for k in c.LAST if a[k] != b[k]]
    assert moved == ["gap4", "dose5"]
    assert a["gap4"] < 0 < b["gap4"]
    assert a["dose5"] / b["dose5"] == pytest.approx(1.1)
    assert a["eob10"] / b["eob10"] == pytest.approx(1.1, abs=1e-3)


def test_handover_schema():
    H = js("handover.json")
    assert H
    for e in H.values():
        assert set(e) == {"value", "unit", "note", "tag", "source", "retrieved"}
        assert e["tag"] in ("a", "b", "c", "m") and e["note"] and e["source"] and e["retrieved"]
        assert math.isfinite(e["value"])
