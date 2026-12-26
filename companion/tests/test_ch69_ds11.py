"""Chapter 69, design studio DS-XI: the numbers printed in the studio come from its programs, the finding holds where
the text says so and fails where it says so, and the two hand-over keys kept for Chapter 70 keep their form."""
import json
import math
import os

from homayoun.report import ROOT

D = os.path.join(ROOT, "companion", "ch69", "expected")
TEXT = open(os.path.join(ROOT, "chapters", "69", "_69-zz-ds11.qmd"), encoding="utf-8").read()


def _j(name):
    with open(os.path.join(D, name), encoding="utf-8") as fh:
        return json.load(fh)


O, T = _j("ds11_plan.json"), _j("ds11_turn.json")
A, B, R = (O["date"][k] for k in ("install", "tests", "ready"))
SINGLE = [(k, x) for k, v in T["single"].items() for x in v]


def has(*parts):
    for p in parts:
        assert p in TEXT, p


def test_dates_printed():
    assert [round(x) for x in (A["mean"], A["sd"], O["day80"], B["mean"], B["sd"], B["p80"])] == [453, 42, 486, 139, 21, 156]
    assert round(R["mean"]) == 592 and round(R["p80"]) == 630 and round(R["sd"]) == 47
    assert abs(592 + 0.84 * 47 - 631) < 0.6 and round(math.hypot(42, 21)) == 47
    assert abs(O["p_p80_sum"] - 0.86) < 0.005 and abs(O["p_plan_sum"] - 0.11) < 0.006
    assert O["plan_sum"] == 538 and O["one_crew"] == 140
    has("$453+139=592$", "$486+156=642$", "$422+116=538$", "روز $630$", "$453+195=648$")


def test_clock_and_readings_of_the_day():
    assert O["contract_day"] == 120 and 422 - 120 == 302
    assert round(O["pct_from_start"]) == 30 and round(O["pct_from_contract"]) == 39 == round(100 * 144 / 366)
    d = O["day"]
    assert [round(x) for x in d["installation_calendar"]] == [648, 689] and [round(x) for x in d["both_working"]] == [829, 882]
    assert round(139 * 7 / 5) == 195 and round(O["money"]["idle_old_day_working"]["mean"], 2) == 0.32
    has("$120$", "$302$", "$144/366=39$", "$882$")
    assert "روز سفارش" not in TEXT and "از سفارش" not in TEXT
    v = O["ready_corr_large"]
    assert v["n"] == 2000000 and abs(v["p80"] - 658) < 0.5 and v["se"] < 0.2


def test_this_run_agrees_with_the_chapters():
    h62, h65, h69 = (json.load(open(os.path.join(ROOT, "companion", c, "expected", "handover.json"), encoding="utf-8")) for c in ("ch62", "ch65", "ch69"))
    assert abs(A["mean"] - h62["chain.mean_length_days_random_durations"]["value"]) < 1.0
    assert abs(A["mean"] - h69["sched.mean_length_days.lognormal"]["value"]) < 0.5
    assert abs(B["mean"] - h65["retest.mean_length_days_mc"]["value"]) < 0.5
    assert abs(O["p80_money"] - O["budget"]) < 4 * math.hypot(O["p80_money_se"], 0.0093)


def test_money_printed():
    m, late = O["money"], O["days_late"]
    assert abs(O["budget"] - 21.5) < 0.05
    assert round(late["old"]) == 106 and round(late["new"]) == 6 and round(O["late_given_late"]) == 31
    assert round(m["idle_old_day"]["mean"], 2) == 0.21 == round(106 * O["idle"], 2) and round(m["idle_new_day"]["mean"], 2) == 0.01
    assert round(O["empty"]["days_new"]) == 44 and round(O["empty"]["Mcu_new"], 2) == 0.04
    new = [O["budget"] + m[k]["mean"] for k in ("idle_old_day", "idle_old_day_once", "idle_empty_new_day", "idle_empty_new_day_once")]
    assert [round(x, 1) for x in new] == [21.7, 21.6, 21.5, 21.5]
    assert max(100 * (x / O["budget"] - 1) for x in new) < 1.05
    assert round(100 * m["idle_and_lost_from_plan"]["p80"] / 21.5) == 5
    assert round(m["no_both"]["mean"], 2) == -0.34


def test_common_part_and_common_unit():
    v = O["overlap"]["old"]
    assert round(v["neither"]) == 65 and round(v["Mcu_neither"], 2) == 0.08 == round(41 * O["idle"], 2)
    # the two causes nearly add up, and the common part stays below either entry
    assert v["Mcu_neither"] < min(-O["money"]["no_both"]["mean"], O["money"]["idle_old_day"]["mean"])
    assert 100 * v["Mcu_neither"] / O["budget"] < 0.5
    assert round(O["common_unit"]["Mcu"], 2) == 0.71 == round(106 * 0.0067, 2) and round(O["common_unit"]["pct_budget"]) == 3
    has("$106\\times0.0067=0.71$", "$(106-65)\\times0.0020=0.08$")


def test_both_promises():
    b = O["both"]
    assert abs(b["new_day"] - 0.64) < 0.005 and abs(b["new_day_linked"] - 0.65) < 0.005 and abs(b["old_day"] - 0.003) < 0.0005
    assert b["low"] - 1e-9 <= b["new_day_linked"] <= b["high"]


def test_finding_and_where_it_fails():
    assert all(x["A"] for _, x in SINGLE)
    st = [x["stage"] for _, x in SINGLE]
    pct = [100 * x["idle_mean"] / x["budget"] for _, x in SINGLE]
    assert round(min(st)) == 71 and round(max(st)) == 218 and round(min(pct), 1) == 0.4 and round(max(pct), 1) == 1.6
    J = T["joint"]
    assert (J["0.1"]["n"], J["0.25"]["n"], J["0.5"]["n"]) == (200, 200, 3000)
    assert (J["0.1"]["turned"], J["0.25"]["turned"], J["0.5"]["turned"]) == (0, 0, 2) and round(J["0.5"]["budget_pct_max"], 1) == 2.9
    c = T["corner_A"]
    assert not c["A"] and [round(c[k]) for k in ("stage", "rival_corr", "rival_fixed")] == [63, 71, -79]
    assert 0.18 < T["edge"]["dur65_A"] < 0.25 and round(T["half_left"]) == 71
    assert 28 < T["base"]["rival_corr"] < 33 and -33 < T["base"]["rival_fixed"] < -28
    for k in ("prob", "med", "lines", "corr"):       # these inputs move neither column of the table
        assert all(x["stage"] == T["base"]["stage"] and x["idle_mean"] == T["base"]["idle_mean"] for x in T["single"][k])


def test_fund_and_risks_without_days():
    f = O["fund"]
    assert [round(f[k], n) for k, n in (("gap", 3), ("stage", 3), ("ten_years", 2))] == [1.005, 1.023, 1.82] and round(f["stage_days"]) == 144
    assert O["money_without_days"] == ["licensing_change", "vendor_replacement", "scope_growth", "utility_connection"]


def test_ground_does_not_move_the_date_and_spares():
    assert abs(O["date"]["install_no_ground"]["p80"] - A["p80"]) < 0.1
    assert O["spares"] == {"1": 4, "3": 9}


def test_two_keys_for_chapter_70():
    h, s = _j("handover.json"), _j("ds11.json")["sched"]
    ks = [k for k in h if k.startswith("ds11.")]
    assert sorted(ks) == ["ds11.schedule.gap_over_plan_days", "ds11.schedule.two_means_difference_over_ch62_se"]
    assert abs(h[ks[0]]["value"] - s["gap"]) < 1e-9 and abs(s["z_two"]) < 1.0
    for k in ks:
        assert h[k]["tag"] == "m" and all(h[k][x] not in ("", None) for x in ("value", "unit", "note", "source", "retrieved"))
