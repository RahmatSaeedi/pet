"""Chapter 73: every relation against a hand calculation, the puzzle, and the hand-over schema.
Nothing here is a patient outcome: each assertion is arithmetic on invented inputs."""
import json
import math
import os

import numpy as np
import pytest

from homayoun.chapters import load

c = load(73, "common")
m = load(73, "model")
z = load(73, "l_puzzle")
ln = load(73, "l_number")
ls = load(73, "l_supply")
we = load(73, "we")

HERE = os.path.dirname(os.path.abspath(__file__))


def test_puzzle_table_and_split():
    r = z.region()
    assert (r["S0"], r["S1"]) == pytest.approx((0.76, 0.71))
    imp, mix = m.mix_split(r["p0"], r["p1"], r["w0"], r["w1"])
    assert (imp, mix) == pytest.approx((0.07, -0.12))
    assert imp + mix == pytest.approx(r["S1"] - r["S0"])
    assert m.mix_threshold(r["p1"], r["S0"]) == pytest.approx(0.09 / 0.35)
    assert z.least_village() == 312


def test_newcomers_bounds():
    q = z.newcomers()
    assert q["lo"] == pytest.approx(760 / 1500) and q["hi"] == pytest.approx(0.84) and q["even"] == pytest.approx(305)


def test_no_reversal_with_a_fixed_mix():
    rng = np.random.default_rng(1)
    p, _ = z.reversal_share(rng, 20000, 0.0)
    assert p == 0.0
    p, se = z.reversal_share(rng, 200000, 0.3)
    assert abs(p - 0.137) < 4 * se


def test_capacity_and_need():
    assert ls.cap_real() == pytest.approx((4500 - c.LOST60) * 0.95)
    assert ls.need_total() == pytest.approx(5014.5, abs=0.1) and c.NEED_FDG == pytest.approx(4309.5, abs=0.1)


def test_reach_hand():
    t = m.max_transit_min(109.77, 3.0, 90.0, 30.0)
    assert t == pytest.approx(109.77 * math.log2(3.0) - 120.0)
    assert m.reach_km(t, 60.0) == pytest.approx(54.0, abs=0.05) and m.reach_km(-10.0, 60.0) == 0.0


def test_spells_hand():
    n, mean = m.spells_daily(0.95, 250)
    assert n == pytest.approx(250 * 0.95 * 0.05) and n * mean == pytest.approx(12.5)
    s = ls.spells()
    assert s["p3d_hand"] == pytest.approx(0.0065475) and s["p3r_hand"] == pytest.approx(0.4013, abs=1e-4)
    assert abs(s["p3r"] - s["p3r_hand"]) < 4 * math.sqrt(.24 / s["Y"])


def test_common_cause_term():
    u = m.diverse_unavailability(0.95, 0.97, 0.10)
    assert u == pytest.approx(0.9 * 0.05 * 0.9 * 0.03 + 0.10 * 0.03)


def test_bounds_width_is_the_unknown_share():
    lo, hi = m.worst_bounds(762 / 880, 0.12)
    assert (lo, hi) == pytest.approx((0.762, 0.882))


def test_records_needed():
    n = m.n_per_period(.08, .06)
    assert n == pytest.approx(2553.6, abs=0.1)
    assert abs(ln.power_sim(np.random.default_rng(2), .08, .06, 2554) - 0.80) < 0.005
    assert m.p_diff_at_least(100, .07, 0) == pytest.approx(1 + sum(m.binom_pmf(100, .07) ** 2))


def test_did_and_pre_trend():
    d = ln.did_all()
    assert (d["naive"], d["did"], d["pre"]) == pytest.approx((-2.5, -1.5, -1.0))


def test_step_recovers_a_noiseless_truth():
    t = np.arange(48)
    y = 14 + 0.04 * t - 3 * (t >= 24)
    f = m.its_fit(y, 24)
    assert f["b"] == pytest.approx([14, 0.04, -3, 0], abs=1e-9)
    assert ln.step_sd_exact()[0] == pytest.approx(0.926, abs=1e-3)


def test_gini_two_verdicts():
    g = m.weighted_gini
    assert g((.8, .5), (1, 1)) == pytest.approx(0.15 / 1.3)
    assert g((.95, .7), (1, 1)) < g((.8, .5), (1, 1)) and g((.05, .3), (1, 1)) > g((.2, .5), (1, 1))


def test_example_series_have_equal_means():
    a, b = we.we2(we.SER_A), we.we2(we.SER_B)
    assert a[:2] == pytest.approx((17.5, 11.5)) and b[:2] == pytest.approx((17.5, 11.5))
    assert a[3] == pytest.approx(0.0) and b[3] == pytest.approx(-6 - 2 / 3)
    assert we.two_lines(we.SER_A) == pytest.approx(0.0) and we.two_lines(we.SER_B) == pytest.approx(-6.0)


def test_both_splits_add_to_the_change():
    r = z.region()
    a = m.mix_split_old(r["p0"], r["p1"], r["w0"], r["w1"])
    assert a == pytest.approx((0.055, -0.105)) and sum(a) == pytest.approx(-0.05)
    o = c.RO
    assert m.mix_split_old(o["before"], o["after"], .2, .6) == pytest.approx((0.028, -0.084))


def test_people_still_waiting_widen_the_bounds():
    assert z.still_waiting(100) == pytest.approx((760 / 1600, 1360 / 1600, 1065 / 1600))
    assert z.still_waiting(0)[:2] == pytest.approx((z.newcomers()["lo"], z.newcomers()["hi"]))


def test_rule_of_the_plan_on_the_puzzle():
    (city, c2), (vill, v2) = z.rule_of_the_plan()
    assert c2 == pytest.approx(2 * math.sqrt((.16 + .1275) / 900)) and city > c2
    assert v2 == pytest.approx(2 * math.sqrt(.24 / 100 + .25 / 600)) and vill < v2


def test_capacity_without_product_days():
    total = we.we1()["now"][4]
    assert total == pytest.approx(214.5, abs=0.1) and ls.cap_with_product() == pytest.approx((4500 - total) * 0.95)


def test_three_production_mornings():
    q, p, sim = ls.three_mornings(6.25, 1.2)
    assert q == pytest.approx(math.exp(-2 / 1.2) * 1.2 * (1 - math.exp(-1 / 1.2))) and p == pytest.approx(0.55, abs=0.005)
    assert abs(sim - p) < 0.005


def test_better_alarm_and_whole_days():
    assert m.any_false_alarm(20, .025) == pytest.approx(0.397, abs=1e-3)
    assert m.mixed_day_effect(.08, .08, 18) == pytest.approx(18) and m.mixed_day_effect(.08, .03, 18) == pytest.approx(7.05, abs=0.01)


def test_handover_schema():
    with open(os.path.join(HERE, "..", "ch73", "expected", "handover.json"), encoding="utf-8") as fh:
        ho = json.load(fh)
    assert len(ho) == 17
    assert ho['capacity.suite_scans_per_year.after_downtime_no_product_and_no_show']['value'] == pytest.approx((4500 - 214.542) * 0.95, abs=0.1)
    assert ho['measurement.its_level_step_sd.24_pre_24_post']['value'] == pytest.approx(0.926, abs=1e-3)
    for k, v in ho.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"} and v["tag"] == "m", k
        assert math.isfinite(v["value"]) and "patient" not in k
    assert ho["reach.f18_km.decay_factor_3"]["value"] == pytest.approx(53.98, abs=0.01)
