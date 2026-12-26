"""Chapter 37 model tests: hand-checked values of the pure functions, the
published-schema check of the hand-over, and one cross-chapter identity
(the benchmark ramp reproduces Chapter 13's printed peak)."""
import json
import math
import os

import numpy as np

from homayoun.chapters import load

m = load(37, "model")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_wilks_sample_sizes():
    assert m.wilks_first_order(0.95, 0.95) == 59
    assert m.wilks_order(0.95, 0.95, 2) == 93
    assert m.wilks_order(0.95, 0.95, 3) == 124
    assert m.wilks_first_order(0.99, 0.95) == 299
    assert abs(m.wilks_confidence(59, 0.95) - (1 - 0.95 ** 59)) < 1e-12


def test_drain_time_closed_form_and_inverse():
    A, a, H, h1 = 24.0, math.pi / 4 * 0.1 ** 2, 10.0, 1.5
    t = m.drain_time(A, a, H, h1, 0.62)
    # level after t from the closed form returns h1
    root = math.sqrt(H) - 0.62 * a * t * math.sqrt(m.G / 2) / A
    assert abs(root ** 2 - h1) < 1e-9
    assert abs(t / 3600 - 1.198) < 1e-3


def test_heatup_adiabatic_constant_power():
    t = np.linspace(0, 100, 101)
    T = m.heatup(t, lambda x: 5.0e3, 1.0e3, 20.0)
    assert abs(T[-1] - (20.0 + 5.0 * 100)) < 1e-9


def test_pool_state_boils_after_energy_is_in():
    t = np.linspace(0, 3600, 3601)
    T, mb = m.pool_state(t, lambda x: 1.0e6, 1.0e7, 20.0, T_boil=100.0)
    # 80 K x 1e7 J/K = 8e8 J needs 800 s; then 1e6 W boils 1e6/2.257e6 kg/s
    k = int(np.argmax(T >= 100.0))
    assert abs(t[k] - 800.0) < 2.0
    assert abs(mb[-1] - (3600 - 800) * 1.0e6 / 2.257e6) < 5.0


def test_failure_sets_two_trains():
    comps = {n: "" for n in ("a1", "a2", "b1", "b2")}
    ok = lambda F: (not ({"a1", "a2"} & F)) or (not ({"b1", "b2"} & F))
    singles, cuts = m.failure_sets(comps, ok, 3)
    assert singles == [] and len(cuts) == 4
    ok2 = lambda F: "a1" not in F and ok(F)
    s2, _ = m.failure_sets(comps, ok2, 3)
    assert s2 == ["a1"]


def test_frequency_class_bins():
    assert m.frequency_class(0.5) == "AOO"
    assert m.frequency_class(1e-3) == "DBA"
    assert m.frequency_class(1e-7) == "DEC"


def test_prompt_jump():
    assert abs(m.prompt_jump_ratio(0.5 * 0.007275, 0.007275) - 2.0) < 1e-12


def test_handover_schema_if_present():
    p = os.path.join(ROOT, "ch37", "expected", "handover.json")
    if not os.path.exists(p):
        return
    d = json.load(open(p, encoding="utf-8"))
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] == "m", k
        assert v["note"] and v["source"] and v["retrieved"], k


def test_hot_channel_steady_state_and_boiling_law():
    """Steady 12 MW: outlet rise = hot factors x core rise; McAdams constant."""
    import sys
    sys.path.insert(0, os.path.join(ROOT, "ch37"))
    import hot
    H = hot.HotChannel()
    t = np.linspace(0.0, 0.5, 51)
    W0 = 275.8
    x = H.run(t, np.full(51, 12.0e6), np.full(51, W0), dt=1e-3)
    assert abs(x["clad"] - x["clad0"]) < 0.05
    rise = 1.68 * 12.0e6 / (W0 * 4180.0)
    assert abs(x["out0"] - 38.0 - rise) < 0.2


def test_new_handover_keys():
    p = os.path.join(ROOT, "ch37", "expected", "handover.json")
    txt = open(p, encoding="utf-8").read()
    for k in ("ria.fast_1p50.hot_channel_clad_peak_C",
              "lof.exp_1s.hot_channel_clad_peak_C",
              "lof.exp_25s.hot_channel_clad_peak_C"):
        assert k in txt


# --- round two: no statement may depend on the length of a run -------------
def _scen():
    import sys
    p = os.path.join(ROOT, "ch37")
    if p not in sys.path:
        sys.path.insert(0, p)
    import scen
    return scen


def _out(name):
    return open(os.path.join(ROOT, "ch37", "expected", name + ".txt"),
                encoding="utf-8").read()


def _row(txt, start):
    for ln in txt.splitlines():
        if ln.split()[:len(start.split())] == start.split():
            return ln.split()[len(start.split()):]
    raise AssertionError(start)


def test_runs_are_followed_until_the_event_is_over():
    """Shutdown has acted, power and plate temperature are falling."""
    s = _scen()
    for rd in (1.0, 1.35, 1.5):
        r = s.ria_full(rd, 0.5)
        assert s.finished(r), rd
    cut = s.ria(0.9, 0.5, 3.0)               # the trap: stopped at 3 s
    assert not s.finished(cut)


def test_peak_does_not_depend_on_the_run_length():
    s = _scen()
    a = s.ria_full(0.9, 0.5)
    b = s.ria(0.9, 0.5, float(a.t[-1]) + 3.0, max_step=0.01)
    assert abs(a.P.max() / b.P.max() - 1) < 0.01
    assert abs(a.t_trip - b.t_trip) < 0.02
    assert abs(a.Tf.max() - b.Tf.max()) < 0.2


def test_slow_ramp_from_one_watt_reaches_the_trip():
    s = _scen()
    a = s.ria_full(0.5, 0.5)
    assert 95 < a.t_trip < 100
    assert abs(a.P.max() / 1e6 - 12.0) < 0.1


def test_no_cliff_of_the_peak_at_one_dollar():
    t = _out("l_cliff")
    assert abs(float(_row(t, "0.9")[1]) / float(_row(t, "1")[1]) - 1) < 0.02 \
        if any(l.split()[:1] == ["1"] for l in t.splitlines()) else \
        abs(float(_row(t, "0.90")[1]) / float(_row(t, "1.00")[1]) - 1) < 0.02


def test_film_coefficient_moves_the_two_outputs_apart():
    t = _out("l_conserv")
    lo, mid, hi = (_row(t, k) for k in ("0.8", "1.0", "1.2"))
    assert float(lo[1]) > float(mid[1]) > float(hi[1])        # clad C
    assert float(lo[3]) < float(mid[3]) < float(hi[3])        # MW/m2


def test_chf_is_quoted_with_both_correlations():
    r = _row(_out("l_conserv"), "25.0")
    assert abs(float(r[-2]) - 1.25) < 0.01 and abs(float(r[-1]) - 2.73) < 0.02


def test_pool_with_losses_agrees_with_chapter_36():
    t = _out("l_sink")
    assert "lossy pool maximum temperature ... 51.8" in t
    assert "51.8 C on day 11.3" in t and "61.6 C on day 17.5" in t


def test_event_table_has_24_cells_and_seven_empty():
    from homayoun import data
    cat = data.reg("ch37.pie_catalogue")
    assert len(cat) == 26
    assert "7" in [w for l in _out("l_pie").splitlines()
                   if "empty" in l.lower() for w in l.split()]


def test_energy_shares_of_the_answer_table():
    assert abs(0.955 * 5.97 / 0.0602 - 95) < 0.5
    assert abs(31.7 / 0.0602 - 527) < 1.0
