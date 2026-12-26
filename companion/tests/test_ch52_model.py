"""Chapter 52 model tests: closed forms, limits, the worked-example results and the
six-field hand-over schema.  Inputs are teaching values, so the tests pin the arithmetic,
not any real equipment."""
import json
import math
import os

import numpy as np

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(52, "model")
c = load(52, "common")


def _json(name):
    with open(os.path.join(ROOT, "companion", "ch52", "expected", name), encoding="utf-8") as fh:
        return json.load(fh)


def test_rms_of_sine():
    f = 50.0
    assert abs(m.rms_numeric(lambda t: 325.0 * np.sin(2 * math.pi * f * t), 1 / f) - 325.0 / math.sqrt(2)) < 1e-6


def test_three_phase_power_is_constant():
    _, pa, pb, pc, tot = m.three_phase_power_samples(1.0, 1.0, math.radians(30), 12)
    assert np.allclose(tot, 1.5 * math.cos(math.radians(30)))


def test_power_triangle():
    q = m.pf_correction_kvar(100.0, 0.8, 0.95)
    assert abs(q - 100.0 * (0.75 - math.tan(math.acos(0.95)))) < 1e-9


def test_motor_start_and_dip():
    # a 22 kW motor on the 125 kVA machine: 16.37 percent, fails the 15 percent classroom threshold
    S = m.motor_start_kVA(22.0, c.MOT["eta_motor"], c.MOT["pf_motor"], c.MOT["lr_multiple"])
    assert abs(m.dip_at_gen(S, 125.0, c.DSL["Xd2_pu"]) - 0.1637) < 5e-5
    assert abs(m.dip_at_gen(S, 160.0, c.DSL["Xd2_pu"]) - 0.1327) < 5e-5
    assert m.dip_at_gen(S, 125.0, 0.15) > c.DSL["dV_max"] > m.dip_at_gen(S, 160.0, 0.15)


def test_beta_factor_limits():
    q = 1e-2
    assert abs(m.beta_parallel_2(q, 0.0) - q * q) < 1e-18
    assert abs(m.beta_parallel_2(q, 1.0) - q) < 1e-18


def test_peukert_roundtrip():
    C = m.peukert_capacity_Ah(30.0, 2.0, 10.0, 1.2)
    assert abs(m.peukert_time_h(C, 30.0, 10.0, 1.2) - 2.0) < 1e-12


def test_markov_rows_sum_to_one():
    Q = np.array([[-2.0, 1.0, 1.0], [3.0, -3.0, 0.0], [1.0, 1.0, -2.0]])
    p = m.markov_steady_state(Q)
    assert abs(p.sum() - 1.0) < 1e-12 and np.allclose(p @ Q, 0.0, atol=1e-12)


def test_six_pulse_fundamental():
    a = m.fourier_coeffs(lambda th: m.six_pulse_current(th, 1.0), 13)
    assert abs(a[1] - 2 * math.sqrt(3) / math.pi) < 1e-3
    assert a[3] < 1e-3 and a[9] < 1e-3       # no triplens in a balanced three-wire line current


def test_handover_schema_six_fields():
    v = _json("handover.json")
    assert len(v) >= 10
    for k, e in v.items():
        assert set(e) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert e["note"] and e["source"] and e["retrieved"], k
        assert e["tag"] in ("a", "b", "c", "m"), k
        assert e["tag"] == "m", k          # every key is this chapter's own arithmetic; assumptions live in the register


def test_valid_rows_never_claim_independence_without_cause():
    v = _json("valid.json")
    assert {r["cat"] for r in v.values()} <= {"ind", "cons", "rerun", "numeric", "approx", "trunc"}
    mc = v["mc"]
    assert mc["n"] == 2_000_000 and mc["se_abs"] > 0 and abs(mc["sigma"]) < 3
    assert v["closed_markov"]["cat"] == "cons" and v["test_interval"]["cat"] == "rerun"
    assert v["campus_ratio"]["cat"] == "approx"


n = load(52, "night")


def test_evening_sums_and_paper_size():
    P, Q, S, conn = n.totals()
    assert abs(P - 164.2) < 1e-9 and abs(conn - 207.0) < 1e-9
    assert max(P * 1.1 / 0.8, S * 1.1) < n.S_G          # large enough on paper


def test_all_at_once_stalls_and_steps_are_carried():
    a = n.simulate(n.at_once())
    b = n.simulate(n.in_steps(), t_end=120.0)
    assert a[-1, 1] < 25.5 and a[-1, 0] < 2.0
    assert b[:, 1].min() > 47.5 and abs(b[-1, 1] - 50.0) < 0.01
    assert n.settled(b) is not None and n.settled(b) < 80.0
    assert abs(b[-1, 4] - sum(v[2] for v in n.groups().values())) < 1e-9


def test_starting_current_is_on_the_nameplate():
    g = n.groups()["fan_exhaust"]
    assert abs(g[3] - 6 * 25.0 / 0.85) < 1e-9 and abs(g[0] - 0.3 * g[3]) < 1e-9
    assert abs(g[2] - 22.5) < 1e-9


def test_two_causes_are_both_needed():
    run = lambda **k: n.simulate(n.at_once(), t_end=30.0, **k)[-1, 1]
    assert run() < 25.5 and run(first=1.0) < 25.5 and run(no_excess=True) < 25.5
    assert run(first=1.0, no_excess=True) > 49.0


def test_spacing_decides_with_a_small_first_step():
    assert n.simulate(n.in_steps(), t_end=60.0, first=0.3)[:, 1].min() > 47.0
    assert n.simulate(n.in_steps(1.0), t_end=60.0, first=0.3)[-1, 1] < 25.5


def test_all_orders_agrees_with_the_single_run():
    od, low = n.all_orders(5.0, 0.5)
    k = od.index(tuple(g for _, g in n.in_steps()))
    assert len(od) == 720 and (low > 47.0).all()
    assert abs(low[k] - n.simulate(n.in_steps(), t_end=60.0)[:, 1].min()) < 0.02


def test_step_loading_is_converged():
    x = n.simulate(n.in_steps(), t_end=40.0)[:, 1].min()
    y = n.simulate(n.in_steps(), t_end=40.0, dt=0.001)[:, 1].min()
    assert abs(x - y) < 0.01


def test_blackout_conditions_are_ordered():
    v = _json("handover.json")
    end = v["reliability.blackout_frequency.one_diesel"]["value"]
    lng = v["reliability.blackout_beyond_battery_frequency.one_diesel"]["value"]
    ever = v["reliability.blackout_any_duration_frequency.one_diesel"]["value"]
    assert end < lng < ever < 0.2
    assert abs(lng / ever - math.exp(-0.5)) < 1e-12
