"""Chapter 54 model tests: hand-checked closed forms and the published
hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(54, "model")
z = load(54, "zone")


def test_t2_growth():
    assert abs(m.q_t2(0.047, 10.0) - 4.7) < 1e-12
    assert abs(m.t_to_q(0.012, 500.0) - math.sqrt(500 / 0.012)) < 1e-12
    assert m.q_profile(1.0, 30.0, 10.0) == 100.0


def test_fire_load():
    assert m.fire_load_mj({"a": 2.0, "b": 1.0}, {"a": 10.0, "b": 5.0}) == 25.0
    assert m.fire_load_density({"a": 2.0}, {"a": 10.0}, 4.0) == 5.0


def test_opening_flow_matches_textbook_order():
    k = m.inflow_coeff(0.7, 293.15, 900.0, 1.2, 9.80665)
    assert 0.50 < k < 0.56                      # the recalled 0.5 is an order check
    zn = m.neutral_ratio(293.15, 900.0)
    assert 0.40 < zn < 0.42
    # inflow = outflow at the neutral plane (mass balance)
    rho_g = 1.2 * 293.15 / 900.0
    d = 1.2 - rho_g
    inn = zn ** 1.5 * math.sqrt(1.2)
    out = (1 - zn) ** 1.5 * math.sqrt(rho_g)
    assert abs(inn - out) / inn < 1e-9 and d > 0


def test_conduction_exact_vs_numerical():
    a = 1.6 / (2300.0 * 900.0)
    e = m.erfc_temp(0.05, 3600.0, a, 20.0, 800.0)
    n = m.slab_const_face(a, 0.6, 0.05, 3600.0, 20.0, 800.0)
    assert abs(e - n) / e < 1e-3


def test_ceiling_jet_scaling():
    f = lambda q, h: m.ceiling_dt(q, h, 0.0, 16.9, 5.38, 0.18)
    assert abs(f(200.0, 3.2) / f(100.0, 3.2) - 2 ** (2 / 3)) < 1e-12
    assert abs(f(400.0, 6.4) / f(400.0, 3.2) - 2 ** (-5 / 3)) < 1e-12
    r = 0.18 * 3.2
    near = 16.9 * 400 ** (2 / 3) / 3.2 ** (5 / 3)
    far = 5.38 * (400 / r) ** (2 / 3) / 3.2
    assert abs(near - far) / near < 0.01


def test_expansion_and_leak():
    v = m.expansion_flow(1000.0, 1.4, 101325.0)
    assert abs(v - 0.4e6 / (1.4 * 101325.0)) < 1e-12
    assert abs(m.leak_dp(m.leak_vdot(25.0, 0.7, 0.04, 0.6), 0.7, 0.04, 0.6)
               - 25.0) < 1e-9
    assert abs(m.expansion_flow(m.q_flip_kw(0.3, 1.4, 101325.0), 1.4,
                                101325.0) - 0.3) < 1e-12


def test_layer_closed_scaling():
    f = lambda al, area: m.layer_time_closed(al, area, 3.2, 2.0, 1.2, 0.071, 0.7)
    assert abs(f(0.047, 120.0) / f(0.047, 60.0) - 2 ** 0.6) < 1e-12
    assert abs(f(0.012, 60.0) / f(0.047, 60.0) - (0.047 / 0.012) ** 0.2) < 1e-12


def room(**k):
    r = dict(area=60.0, height=3.2, A_cor=0.06, y_cor=2.1, A_out=0.02, p_cor=2.9, fan=0.0, Cd=0.6, rho_a=1.2, T_a=293.15,
             h_vol=1.4 * 101325.0 / 0.4, share=0.3, c_plume=0.071, conv=0.7)
    r.update(k)
    return r


FIRE = dict(alpha=0.047, Q_max=100.0)


def test_zone_without_expansion_no_smoke_leaves():
    x = z.run(room(share=0.0), FIRE, t_end=300.0, dt=0.5)
    assert x["vol"] < 0.05


def test_zone_layer_follows_closed_form_without_expansion():
    x = z.run(room(share=0.0, p_cor=0.0), dict(alpha=0.047, Q_max=None), t_end=100.0, dt=0.1, trace=True)
    t = z.time_to(x["rows"], 2.0)
    assert abs(t - m.layer_time_closed(0.047, 60.0, 3.2, 2.0, 1.2, 0.071, 0.7)) < 0.6


def test_zone_expansion_volume_is_the_energy_balance():
    x = z.run(room(), FIRE, t_end=200.0, dt=0.1, trace=True)
    heat = sum(0.3 * r["Q"] * 0.1 for r in x["rows"])
    assert abs(sum(r["vexp"] * 0.1 for r in x["rows"]) * 354.6375 - heat) / heat < 1e-6


def test_puzzle_order():
    tight = z.run(room(), FIRE, t_end=300.0, dt=0.5)
    fan = z.run(room(fan=0.17), FIRE, t_end=300.0, dt=0.5)
    assert tight["first"] is not None and tight["vol"] > 1.0
    assert fan["first"] is None and fan["vol"] == 0.0


def test_two_causes_apart():
    """Neither cause alone gives the whole; expansion is the larger part."""
    both = z.run(room(), FIRE, dt=0.5)
    light = z.run(room(added=False), FIRE, dt=0.5)
    cold = z.run(room(share=0.0), FIRE, dt=0.5)
    assert cold["first"] is None
    assert light["first"] > both["first"] + 20 and 0.1 < light["vol"] / both["vol"] < 0.4


def test_start_follows_the_top_of_the_gap():
    f = lambda y: z.run(room(y_cor=y), FIRE, dt=0.5)["first"]
    assert f(0.02) is None
    assert f(3.2) < f(2.1) < f(1.0)


def test_cold_walls_keep_the_order_and_cut_the_volume():
    base = z.run(room(), FIRE, dt=0.5)
    wall = z.run(room(h_wall=20.0, share0=0.7), FIRE, dt=0.5)
    fan = z.run(room(h_wall=20.0, share0=0.7, fan=0.17), FIRE, dt=0.5)
    assert abs(wall["first"] - base["first"]) < 5 and wall["vol"] < 0.5 * base["vol"] and fan["first"] is None


def test_soot_is_conserved():
    s = z.run(room(fan=0.17, soot=1e-6), FIRE, dt=0.5)["soot"]
    assert abs(s["room"] + s["cor"] + s["out"] + s["fan"] - s["made"]) < 1e-9 * s["made"] + 1e-15


def test_dying_fire_draws_air_in():
    x = z.run(room(h_wall=20.0, share0=0.7), dict(FIRE, out=300.0), t_end=310.0, dt=0.5, trace=True)
    assert x["rows"][-1]["vexp"] < 0


def test_gas_ratio():
    assert abs(m.agent_ratio_vented(20.9, 14.0) - math.log(20.9 / 14.0)) < 1e-15
    assert m.agent_ratio_sealed(20.9, 14.0) > m.agent_ratio_vented(20.9, 14.0)


def test_series_and_votes():
    assert abs(m.series_hold([0.1, 0.1]) - 0.81) < 1e-12
    assert abs(m.miss_1oo2(0.02) - 4e-4) < 1e-15
    assert m.spurious_2oo2(0.5, 60.0) < 1e-5


def test_handover_schema_and_values():
    path = os.path.join(ROOT, "companion", "ch54", "expected",
                        "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) == 15
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source",
                          "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
    assert abs(d["confinement.q_flip_kW"]["value"] - 201.15) < 0.01
    assert d["smoke.layer_2m_time_s"]["value"] > d["detect.smoke_time_s"]["value"]
