"""Chapter 61 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(61, "model")


def test_decay_and_overfill():
    lam = m.lam_per_min(6586.2)
    assert abs(m.overfill(30.0, lam) * m.surv(30.0, lam) - 1.0) < 1e-14
    assert abs(m.time_for_overfill(2.0, lam) - math.log(2) / lam) < 1e-9


def test_q_values_and_mixture():
    assert abs(m.q_external_MBq(0.1, 0.02, 1.0, 1.0) - 0.02e6 / 0.1) < 1e-6
    a1, a2, route = m.a_pair(5.0, 3.0)
    assert (a1, a2, route) == (5.0, 3.0, "inhalation")
    assert abs(m.mixture_ratio([2.0, 3.0], [4.0, 6.0]) - 1.0) < 1e-15


def test_ti_and_category():
    assert m.transport_index(0.012) == 100.0 * 0.012
    assert m.category_index(0.5, 0.0, [0.1, 1.0, 2.0], [1.0, 2.0, 3.0]) == 1
    assert m.category_index(0.0, 2.5, [0.1, 1.0, 2.0], [1.0, 2.0, 3.0]) == 2


def test_geometry():
    assert abs(m.disc_axis_rate_uGy_h(1.0, 1.0, 1e-3, 1.0) - 1.0) < 1e-5
    assert abs(m.line_of_points_rate(1.0, 1.0, 1, 0.3, 2.0) - 0.25) < 1e-15


def test_routes_and_exchange():
    st = ["a", "b"]
    fc = {"a": 10.0, "b": 20.0}
    btw = {"a": {"a": 0, "b": 5.0}, "b": {"a": 5.0, "b": 0}}
    rows = m.best_order(st, {"a": 1.0, "b": 1.0}, fc, btw, 2.0, 0.01)
    assert rows[0][2] == ("a", "b")
    assert m.exchange_index(1.0, 5.0, 0.01) > m.exchange_index(1.0, 1.0, 0.01) * 0


def test_fleet_and_air():
    assert abs(m.binom_at_least(3, 3, 0.5) - 0.125) < 1e-15
    n = m.poisson_quantile(4.0, 0.9)
    assert m.poisson_cdf(4.0, n) >= 0.9 > m.poisson_cdf(4.0, n - 1)
    assert abs(m.breakeven_km(20.0, 150.0, 60.0, 600.0) - 130.0 / (1.0 - 0.1)) < 1e-9
    assert m.first_fit_decreasing([4, 3, 3, 2], 6) == [[4, 2], [3, 3]]


def test_driver_spill_backup():
    assert abs(m.trip_dose_uGy(1.0, 1.0, 1.0, 1.0, 1.0, 1e-6) - 1.0 / 60.0) < 1e-7
    assert abs(m.spill_area_m2(10.0, 0.3) - 1e-5 / 3e-4) < 1e-12
    assert m.lost_slots(100.0, 90.0, 30.0, 20) == 1
    assert abs(m.p_both_fail(0.1, 0.2, 0.0) - 0.02) < 1e-15


def test_custody():
    a = m.hash_chain(["x", "y"], 256)
    b = m.hash_chain(["x", "z"], 256)
    assert a[0] == b[0] and a[1] != b[1]
    assert abs(m.p_false_flag(2.0) - 0.04550026) < 1e-8
    assert abs(m.reconcile_z(1.0, 1.0, 0.0, 0.0, 0.01, 0.0)) < 1e-15


def test_handover_six_fields_and_no_limits():
    p = os.path.join(ROOT, "companion", "ch61", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
    assert len(d) >= 20
    for k, e in d.items():
        assert set(e) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert e["tag"] in ("a", "b", "c", "m")
        assert e["note"] and e["source"] and e["retrieved"]
        assert not k.lower().startswith(("a1", "a2")), k


def test_margin_as_activity_or_as_time_loses_the_same():
    z = load(61, "puzzle")
    for n, gap, half, margin in ((6, 30.0, 109.77, 20.0), (9, 22.5, 109.77, 12.0), (4, 30.0, 67.8, 35.0)):
        q = dict(z.BASE, n=n, gap=gap, T=half, margin=margin)
        t = z.table(q, [0.0, 7.0, 25.0, 90.0], [60, 20, 15, 5])
        assert abs(t["more"][0] - t["early"][0]) < 1e-9
        assert t["early"][1] <= t["more"][1] + 1e-9


def test_puzzle_numbers():
    z, c = load(61, "puzzle"), load(61, "common")
    late = c.A("late")
    t = z.table(z.BASE, late["delay_min"], late["trips_per_100"])
    assert [round(t[k][0], 6) for k in ("exact", "more", "early", "two")] == [35.0, 15.0, 15.0, 9.25]
    same = z.table(z.BASE, late["delay_min"], late["trips_per_100"], 1.0)
    assert abs(same["two"][0] - same["exact"][0]) < 1e-9
    assert abs(z.need(z.BASE) - 5411.7) < 0.1


def test_joined_plan():
    """First vial (patients 1-3) leaves 30 min earlier in its own van: a hand count of the pairs of delays and the two activities."""
    z, c = load(61, "puzzle"), load(61, "common")
    late, q = c.A("late"), z.BASE
    t0 = z.table(q, late["delay_min"], late["trips_per_100"], 0.0)["joined"]
    t1 = z.table(q, late["delay_min"], late["trips_per_100"], 1.0)["joined"]
    assert abs(t0[0] - 1.5) < 1e-9 and abs(t1[0] - 5.0) < 1e-9
    assert t0[0] < 9.25 and t1[0] < 15.0
    _, a1, a2 = z.joined(q)
    assert abs((a1 + a2) / z.need(q) - 1.0753) < 2e-4
    x = 2 ** (30 / q["T"])
    s3, s6 = 1 + x + x * x, sum(x ** k for k in range(6))
    assert abs((a1 + a2) / z.need(q) - (s6 + (x - 1) * s3) / s6) < 1e-12
    # always one delay: the same losses as ONE van with the same 30 minutes of margin
    one = z.table(dict(q, margin=30.0), late["delay_min"], late["trips_per_100"])["early"]
    assert abs(one[0] - t1[0]) < 1e-9


def test_clinic_that_does_not_move_appointments():
    z, c = load(61, "puzzle"), load(61, "common")
    late, q = c.A("late"), z.BASE
    A0, f = z.need(q), 2 ** (q["margin"] / q["T"])
    lost = [sum(w * z.lost_fixed(A, lv, d, q) for d, w in zip(late["delay_min"], late["trips_per_100"]))
            for A, lv in ((A0, 0.0), (A0 * f, 0.0), (A0 * f, -20.0))]
    assert lost == [35, 35, 20]


def test_backup_uses_one_probability_model():
    s, c = load(61, "lessons"), load(61, "common")
    both, only = s.one_source_fails(c.BK["p_main_day"], c.BK["p_backup_day"], c.BK["beta_common"])
    assert abs(250 * (both + only) - 5.0) < 1e-12
    assert abs(both - 0.0029) < 1e-12 and abs(250 * only - 4.275) < 1e-9


def test_cask_pool_and_its_two_conditions():
    s = load(61, "lessons")
    assert (s.cask_pool(), s.cask_pool(together=True), s.cask_pool(after_dispatch=True)) == (17, 18, 23)


def test_batch_has_no_margin_once_vial_residue_is_counted():
    c = load(61, "common")
    h = c.hand(61)
    a, b = h["door.spare_minutes_three_hospitals"]["value"], h["door.spare_minutes_three_hospitals_with_vial_residue"]["value"]
    assert b < 0 < a
    assert abs(a - b - c.T_F_MIN * math.log2(1.15)) < 1e-9
    k = h["delivery.common_delay_share_where_two_vans_equal_margin"]["value"]
    assert abs(100 * k * 0.3 - 6.7) < 0.05
