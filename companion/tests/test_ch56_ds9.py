"""Design studio DS-IX (chapter 9 of the teaching report): hand-checked tests.

One outage night: store over flow, who waits for whom, what turns the answer. Hand arithmetic
of the relations the studio teaches, and the numbers typed in its text against what the
programs give now. Nothing here writes a file.
"""
import glob
import io
import math
import os
import re

import pytest

from homayoun import data
from homayoun.chapters import load

import sys
lib = load(56, "ds9_lib")
sys.modules.setdefault("ds9_lib", lib)
night = load(56, "ds9_night")
sys.modules.setdefault("ds9_night", night)
turn = load(56, "ds9_turn")
sys.modules.setdefault("ds9_turn", turn)
cdr = load(56, "ds9_cdr")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CH = os.path.join(ROOT, "chapters", "56")


def read(name):
    with io.open(os.path.join(CH, name), encoding="utf-8") as fh:
        return fh.read()


def test_air_store_by_hand_and_against_the_owner():
    assert lib.air_store_L() == pytest.approx(1400 * 2.5e5 / 101325)
    c = {x[0]: x for x in night.air_cases()}
    t = [c[k][1] for k in ("listed", "listed+bound", "listed+assumed", "all+assumed", "start 6", "start 6, all")]
    assert [round(x, 1) for x in t] == [48.9, 40.8, 31.2, 20.5, 18.7, 12.3]
    assert 60 * t[0] == pytest.approx(lib.val(56, "air.ride_through_s"), rel=1e-9)
    assert 60 * t[2] == pytest.approx(lib.val(56, "air.ride_through_with_leak_s"), rel=1e-9)
    assert lib.LEAK_BOUND == 14 == round(0.1e5 / 101325 * 1400 / 10)
    assert lib.air_proportional_min() == pytest.approx(37, abs=0.5) and lib.air_adiabatic_min() == pytest.approx(23, abs=0.5)


def test_refill_after_the_grid_returns():
    a = lib.AIR
    # the whole 4.5 bar by hand, all flows constant
    assert lib.refill_min() == pytest.approx(1400 * 4.5e5 / 101325 / (200.53 - 110.695), rel=1e-3)
    # with the leak of the gauge test the loop is not empty in the morning: hole law of Chapter 56
    tau = 1400 * 8.01325 / (1.01325 * 14)
    p = 5.51325 * math.exp(-(720 - 40.84) / tau) - 1.01325
    assert p == pytest.approx(1.3, abs=0.03) and lib.loop_gauge(14, 720 - 40.84) == pytest.approx(p, abs=1e-3)
    c = {x[0]: x for x in night.air_cases()}
    assert [round(c[k][3]) for k in ("listed", "listed+puzzle leak", "listed+bound", "listed+assumed", "all+assumed")] == [0, 5, 38, 69, 194]
    assert min(x[4] for x in c.values()) == pytest.approx(11.2, abs=0.05) and max(x[4] for x in c.values()) == pytest.approx(15.0, abs=0.05)
    # more use than the compressor gives: the loop never comes back, and nothing divides by zero
    assert lib.refill_min(dict(a, use=400.0)) == math.inf


def test_tower_water():
    ev, dr = lib.tower_loss_kg(12)
    assert ev == pytest.approx(1416 * 0.846, rel=1e-3) and dr == pytest.approx(331.5 * 12, rel=1e-3)
    assert lib.tower_h(10.0) == pytest.approx(0.69, abs=0.01)      # Chapter 49: 0.7 h at ten megawatts
    assert lib.tower_h(blow=True) == pytest.approx(10000 / (3978 / 12 + 1198 / 12 + 4387), abs=0.05)
    assert lib.tower_h(extra_MW=lib.pump_heat_MW()) == pytest.approx(21, abs=0.2)
    for n in (1, 10):
        assert 23 < lib.tower_h(cycles=n) < 25
    # one hour of decay heat lies above the 114 kW reached at its end
    assert lib.decay_MWh(1) > 0.114


def test_gaps():
    g = night.gaps()
    assert g["air"] == pytest.approx(12 + lib.refill_min() / 60 - 3454.23 / 110.695 / 60, abs=1e-3)
    assert 3600 * g["fan"] == pytest.approx(9)
    assert [round(x, 1) for x in turn.fan_gaps()["quarter"]] == [12, 0, 1]
    assert night.gaps(blow=True)["tower"] == pytest.approx(10, abs=0.05)
    assert [k for k, v in g.items() if v] == ["fan", "air"]


def test_changed_inputs_really_change_and_the_answer_stays():
    z, o = night.base(), turn.one_at_a_time()
    assert len(z) == 17 and len(o) == 102 and set(o.values()) == {"air"}
    for q in (0.0, 14.0, None):
        assert set(turn.one_at_a_time(q, True).values()) == {"air"}
    base = night.links()
    for k in z:                                      # no input is without effect
        assert night.links(dict(z, **{k: 0.5 * z[k]})) != base, k
    for f in (0.10, 0.25, 0.50):
        assert turn.together(f)["first"] == {"air": 1.0} and turn.together(f)["open_first"] == 1.0
    assert turn.together(0.5, 0.0)["first"]["air"] > 0.999
    assert turn.together(0.5, 0.0, True)["first"]["air"] == pytest.approx(0.83, abs=0.01)
    assert turn.together(0.5, None, True)["first"]["air"] == pytest.approx(0.98, abs=0.01)


def test_what_turns_the_answer():
    z = night.base()
    assert night.longest(dict(z, out=31.0 / 60)) == "fan" and night.longest(dict(z, out=31.6 / 60)) == "air"
    assert turn.air_carried(45 / 3600) == "fan"
    # the corner no draw reached: every air input helpful by half, and half the outage
    y = dict(z, V=1.5 * z["V"], p1=1.5 * z["p1"], p2=0.5 * z["p2"], use=0.5 * z["use"], share=0.5 * z["share"], leak=0.5 * z["leak"], out=6.0)
    assert night.gaps(y)["air"] == 0 and night.longest(y) == "fan"
    assert turn.worst(0.5) == pytest.approx(7.56, abs=0.01)
    assert turn.longer_than(lib.air_h()) == pytest.approx(0.88, abs=0.005) and turn.longer_than(12) == pytest.approx(0.05, abs=0.001)
    assert turn.longer_than(48.9 / 60) == pytest.approx(0.82, abs=0.005) and 4 * math.log(2) == pytest.approx(2.8, abs=0.05)


def test_rooms_are_chapter_51s_table():
    p = turn.rooms()
    typed = {"base": (2.9, -5.4, -10.1), "cell": (4.9, -1.1, -1.1), "lab": (7.2, 3.0, -5.8), "exhaust": (12.8, 11.0, 10.8), "supply": (-7.6, -12.9, -16.8), "all": (0, 0, 0)}
    for k, v in typed.items():
        assert [round(x, 1) + 0.0 for x in p[k]] == pytest.approx(list(v), abs=1e-9)
    assert 60 * 0.1 / (2.5 / 48.9) == pytest.approx(117, abs=1)
    assert 60 * 0.1 / turn.slope_bar_min() == pytest.approx(75, abs=0.5)


def test_store_turned_round_and_the_second_way():
    s = cdr.sizes()
    assert s["air"] == pytest.approx(32, abs=0.5) and s["air_x"] == pytest.approx(23, abs=0.2)
    assert s["air_window"] == pytest.approx(23, abs=0.2) and s["add_L"] == pytest.approx(91, abs=0.5)
    assert s["fuel"] == pytest.approx(532, abs=0.5) and s["full_L"] == pytest.approx(1244, abs=0.5)
    assert 1.4 * s["air_x_dry"] == pytest.approx(21, abs=0.5) and s["air_x_dry"] == pytest.approx(15, abs=0.5)
    assert lib.air_floor_kW() == pytest.approx(101325 * 0.2005 / 60 * math.log(801325 / 101325) / 1000, rel=1e-3)
    assert night.loads_row("utility_plant") / lib.air_floor_kW() == pytest.approx(40, abs=0.2)
    f, tot = turn.on_diesel(40, 28)
    assert f == 0 and tot == pytest.approx(194)
    f, tot, rated, off = turn.on_full_diesel(40, 28)
    assert f == pytest.approx(49.1, abs=0.05) and tot < rated == pytest.approx(504) and off < 0.01
    assert lib.NIGHT.motor(40, lib.EV_PF)[2] == pytest.approx(85, abs=0.5)
    assert turn.on_diesel(3, 2)[0] == pytest.approx(49.4, abs=0.05)


def test_two_values_under_one_name():
    # retention: only the flow differs between Chapters 47 and 54
    g = data.reg("gt.firewater")
    k47, k54 = lib.val(47, "firewater.retention_design_m3"), lib.val(54, "water.retention_design_own_demand_m3")
    fb = 1 + g["freeboard_fraction"]
    other = k47 / fb - g["flow_L_min"] * g["duration_min"] / 1e3
    assert fb * (lib.val(54, "water.demand_L_min") * g["duration_min"] / 1e3 + other) == pytest.approx(k54)
    # the air: only the leak
    assert 48.9 / 31.2 == pytest.approx(lib.air_flow() / (lib.AIR["use"] * lib.AIR["share"]), abs=2e-3)


def test_interface_table_keeps_its_empty_cells():
    t, n, k, dmp = night.matrix_table()
    assert (n, k, t.split("tbl-ch56")[0].split("فصل ۵۲")[0].count("| ؟")) == (21, 12, 9)
    assert dmp == pytest.approx(19.0, abs=0.05)
    d = night.loads()
    assert round(d["part9"], 1) == 400.9 and round(d["total"], 1) == 658.3
    assert sum(night.loads_row(i) for i in ("primary_pumps", "decay_pump", "secondary", "reactor_ic")) == pytest.approx(221, abs=0.5)
    assert "$400.9$" in read("_56-zz-ds9.qmd")


def test_text_carries_the_programs_numbers():
    s = read("_56-zz-ds9.qmd")
    for x in ("31.2", "$41$", "$49$", "110.7", "=69$ دقیقه", "$38$ دقیقه", "$88$ درصد", "$82$ درصد", "$49.1", "$49.4", "$2$ تا $17$ درصد", "$7.6$ ساعت", "$1.3$ بار"):
        assert x in s, x
    for name in re.findall(r"include /chapters/56/(\S+)", s):
        assert os.path.exists(os.path.join(CH, name))


def test_every_table_and_figure_named_exists_and_nothing_old_is_left():
    s = read("_56-zz-ds9.qmd") + "".join(io.open(f, encoding="utf-8").read() for f in glob.glob(os.path.join(CH, "_56-gen-ds9-*.qmd")))
    made = set(re.findall(r"\{#((?:tbl|fig|sec|eq)-ch56-(?:ds9|zz)[\w-]*)", s))
    used = set(re.findall(r"@((?:tbl|fig|sec|eq)-ch56-(?:ds9|zz)[\w-]*)", s))
    assert used <= made, used - made
    have = {os.path.basename(f) for f in glob.glob(os.path.join(CH, "_56-gen-ds9-*.qmd"))}
    assert have == {f"_56-gen-ds9-{n}.qmd" for n in ("inputs", "power", "air", "matrix", "sheets", "loss", "night", "turn", "size", "ledger", "cdr")}
