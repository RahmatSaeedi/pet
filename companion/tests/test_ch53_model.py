"""Chapter 53 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(53, "model")


def test_two_of_three_closed_form():
    q = 3.5232e-3
    hand = 3.0 * q ** 2 * (1.0 - q) + q ** 3
    assert abs(m.missed_trip(q, 3, 2) - hand) < 1e-18
    assert abs(m.missed_trip(q, 2, 1) - q ** 2) < 1e-18


def test_critical_loop_gain_hand_values():
    assert abs(m.loop_critical_gain(0) - 2.0) < 1e-12
    assert abs(m.loop_critical_gain(1) - 1.0) < 1e-12
    assert abs(m.loop_critical_gain(2) - 2.0 * math.sin(math.pi / 10.0)) < 1e-12


def test_srss_three_four_five_and_sample_size():
    assert abs(m.srss([0.6, 0.8]) - 1.0) < 1e-12
    assert m.audit_sample_size(0.05, 0.95) == 59
    assert m.failure_free_demands(1e-3, 0.95) == 2995


def test_handover_schema_and_values():
    path = os.path.join(ROOT, "companion", "ch53", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) == 14
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
    # every value of this chapter is the book's own arithmetic on invented inputs
    assert all(v["tag"] == "m" for v in d.values())
    q = d["vote.channel_unavailability"]["value"]
    assert abs(q - (1.6e-6 * 4380.0 / 2.0 + 2.4e-6 * 8.0)) < 1e-15
    assert d["software.failure_free_demands"]["value"] == 2995
    assert d["audit.zero_acceptance_n"]["value"] == 59
    assert abs(d["setpoint.srss_2sigma_au"]["value"] - math.sqrt(2.82)) < 1e-12
    assert abs(d["setpoint.window_au"]["value"] - (100.0 - 1.9793 - 0.35 - 96.0)) < 1e-3
    assert abs(d["data.decay_error_per_2min_clock"]["value"] - (1.0 - 2.0 ** (-2.0 / 109.77))) < 1e-6
    # with beta = 0.10 both votes sit on the floor beta q, so they differ by about 5 percent
    ratio = d["vote.miss_2oo3_beta"]["value"] / d["vote.miss_1oo2_beta"]["value"]
    assert 1.05 < ratio < 1.06


def test_puzzle_each_big_cause_is_needed_and_neither_is_enough_alone():
    ag = load(53, "agree")
    v = ag.verdict()
    assert {k for k in v if v[k]["needed"]} == {"standard", "drift"}
    assert not any(v[k]["enough_alone"] for k in v)
    assert ag.wrong(("standard", "drift")) and not ag.wrong(("supply", "position"))
    assert sum(ag.wrong(s) for s in ag.subsets()) == 4
    # the agreement of the three chambers does not depend on the shared causes
    for s in ag.subsets():
        assert abs(ag.spread(ag.readings(s)) - 0.004) < 1e-12
    lo, hi = ag.verdict_range()
    assert 0.0387 < lo < 0.04 < hi < 0.0543


def test_allowable_value_lies_between_command_level_and_analytical_limit():
    v = json.load(open(os.path.join(ROOT, "companion", "ch53", "expected", "valid.json"), encoding="utf-8"))
    assert 96.0 < v["sp_tsp"] < v["sp_av"] < 100.0
    assert abs(v["sp_av"] - 99.1025) < 1e-3


def test_round_two_numbers_are_in_the_reports():
    base = os.path.join(ROOT, "companion", "ch53", "expected")
    v = json.load(open(os.path.join(base, "valid.json"), encoding="utf-8"))
    assert 0.6 < v["rb_drift10"] / (100 if v["rb_drift10"] > 1 else 1) < 0.72
    more = open(os.path.join(base, "l_more.txt"), encoding="utf-8").read()
    for s in ("98.473", "0.985", "0.0674", "0.445"):
        assert s in more, s
    # staggering three tests by a third of the interval: 3 (1/3 - s(1-s)/2) = 2/3
    s = 1 / 3
    assert abs(3 * (1 / 3 - s * (1 - s) / 2) - 2 / 3) < 1e-12


def test_eight_cases_and_common_part_of_spurious_rate():
    assert abs(m.missed_trip(0.1, 3, 2) - 0.028) < 1e-12
    lam = 1e-5
    # 1oo2: (1-b) lam twice plus b lam, to first order in lam t_r
    assert abs(m.spurious_rate_beta(lam, 8.0, 2, 1, 0.1) / (1.9 * lam) - 1) < 1e-3
