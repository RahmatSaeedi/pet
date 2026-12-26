r"""Chapter 44 model tests (hand-checked closed forms and published hand-over)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(44, "model")


def test_found_and_needed():
    assert abs(m.p_found(0.25, 6) - (1 - 0.75 ** 6)) < 1e-15
    assert m.k_needed(0.30, 0.95) == 9 and m.k_needed(0.05, 0.95) == 59


def test_chapman_hand_value():
    n, var = m.chapman(15, 12, 6)
    assert abs(n - (16 * 13 / 7 - 1)) < 1e-12 and var > 0


def test_ladder_closed_form_matches_scan():
    best, th = m.corner_lmax(1.8, 1.8, 0.0)
    assert abs(best - 2 * math.sqrt(2) * 1.8) < 1e-7
    assert abs(math.degrees(th) - 45.0) < 0.05
    assert abs(m.ladder_closed(1.5, 3.0) - (1.5 ** (2 / 3) + 3.0 ** (2 / 3)) ** 1.5) < 1e-12
    b2, t2 = m.corner_lmax(1.5, 3.0, 0.0)
    assert abs(b2 - m.ladder_closed(1.5, 3.0)) < 1e-6
    assert abs(math.tan(t2) ** 3 - 1.5 / 3.0) < 2e-3 or abs(math.tan(t2) ** 3 - 3.0 / 1.5) < 2e-3


def test_corner_width_reduces_by_two_w_at_equal_corridors():
    best0, _ = m.corner_lmax(1.8, 1.8, 0.0)
    best, _ = m.corner_lmax(1.8, 1.8, 1.4)
    assert abs((best0 - best) - 2.8) < 1e-6


def test_sling_and_pendulum():
    assert abs(m.sling_tension(40.0, 90.0) - 20.0) < 1e-12
    assert abs(m.sling_tension(40.0, 45.0) - 40.0 / math.sqrt(2)) < 1e-12
    assert abs(m.pendulum_period(6.0) - 2 * math.pi * math.sqrt(6.0 / 9.81)) < 1e-12


def test_pass_dose_is_one_over_b_and_matches_arctan():
    d1 = m.pass_dose_uGy(0.1345, 10000.0, 1.0, 1.2)
    d2 = m.pass_dose_uGy(0.1345, 10000.0, 2.0, 1.2)
    assert abs(d1 / d2 - 2.0) < 1e-12
    assert abs(m.pass_dose_uGy(0.1345, 10000.0, 1.0, 1.2, -1e9, 1e9) - d1) / d1 < 1e-8
    assert abs(m.frac_within(1.0) - 0.5) < 1e-15


def test_envelope_series_and_dew_margin():
    U, R = m.u_value([20.0, 200.0, 100.0], [0.9, 1.7, 0.035], 0.13, 0.04)
    assert abs(U * R - 1.0) < 1e-15
    tsi = m.t_surface(U, 0.13, 20.0, -10.0)
    assert abs(tsi - (20.0 - 0.13 * U * 30.0)) < 1e-12
    assert m.infiltration_W(0.1, 12000.0, 27.0) > 0


def test_decon_and_wait():
    assert abs(m.decon_residual(0.0, 0.7, 0.0, 4) - 0.3 ** 4) < 1e-15
    assert abs(m.wait_time_h(100.0, 1.829) - 1.829 * math.log2(100.0)) < 1e-12
    assert m.cycles_to(0.01, 0.0, 0.7, 0.0) == 4


def test_lognormal_init_and_weak_link():
    p, mu, sig = m.init_prob_exact(100.0, 35.0, 0.2, 3.5, 1.4)
    assert abs(p - 0.5) < 1e-12 or p < 0.5
    assert abs(math.exp(mu) - 100.0) < 1e-9
    assert abs(m.weakest_link(0.002, 500) - (1 - 0.998 ** 500)) < 1e-15
    assert abs(m.carb_time_years(40.0, 3.0) - (40.0 / 3.0) ** 2) < 1e-12


def test_mm1_hand_value():
    rho, mu = m.mm1(30.0, 60.0)
    assert abs(rho - 0.5) < 1e-15
    assert abs(m.mm1_wq_s(30.0, 60.0) - 60.0) < 1e-12
    assert m.mm1_wq_s(60.0, 60.0) == float("inf")


def test_handover_schema_and_values():
    path = os.path.join(ROOT, "companion", "ch44", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) == 21
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
    assert abs(d["envelope.U_value"]["value"] - 0.3799479) < 1e-6
    assert abs(d["route.plug_mass_t"]["value"] - 6.71876) < 1e-4
    assert abs(d["lift.leg_tension_60deg_kN"]["value"] - 38.05375) < 1e-3


def test_burst_closed_form_and_the_drill():
    b = load(44, "burst")
    for k in (1, 5, 17, 20):
        assert abs(b.burst(20, k, 3.0, 45.0) - (45.0 * k - 3.0 * (k - 1))) < 1e-9
    assert b.burst(20, 17, 3.0, 22.5) == 334.5
    assert b.burst(10, 9, 3.0, 45.0) == 381.0
    assert b.burst(20, 17, 3.0, 45.0, servers=2) == 357.0
    assert b.burst(20, 17, 3.0, 45.0, "priority") == 87.0


def test_fitts_line_reproduces_the_read_table():
    d = json.load(open(os.path.join(ROOT, "companion", "ch44", "expected", "valid.json"), encoding="utf-8"))
    assert abs(d["burst_base"] - 717.0) < 1e-9


def test_two_persons_and_hidden_lines():
    b = load(44, "burst")
    for k in range(1, 21):
        assert abs(b.burst(20, k, 3.0, 45.0, servers=2) - b.two_person_time(k, 3.0, 45.0)) < 1e-9
    assert b.two_person_time(8, 5.0, 45.0) == 150.0
    for g in (10.0, 22.5):          # the closed form holds up to 2 gap = service
        for k in range(1, 21):
            assert abs(b.burst(20, k, g, 45.0, servers=2) - b.two_person_time(k, g, 45.0)) < 1e-9
    assert abs(b.burst(20, 8, 40.0, 45.0, servers=2) - b.two_person_time(8, 40.0, 45.0)) > 1.0
    assert b.hidden_half(20, 17, 3.0, 45.0) == 357.0       # 9 x 45 - 48


def test_waiting_for_a_mixture():
    # one nuclide: T log2(1/target); a second one that never decays leaves its share
    assert abs(m.mixture_wait_h(0.125, [2.0], [1.0]) - 6.0) < 1e-9
    t = m.mixture_wait_h(0.01, [1.0, 10.0], [1.0, 0.01])
    assert abs(2 ** (-t) + 0.01 * 2 ** (-t / 10) - 0.0101) < 1e-9


def test_refraction_and_fixed_service():
    w, a, t = 0.6, 0.4, 0.15
    bare = 2 * math.degrees(math.atan(w / 2 / (a + t)))
    assert abs(m.window_fov_refracted_deg(w, a, t, 1.0) - bare) < 1e-9
    assert m.window_fov_refracted_deg(w, a, t, 1.5) > bare
    assert abs(m.md1_wq_s(60, 45) - 67.5) < 1e-9


def test_late_answers_add_a_wait_not_a_median():
    none = m.p_late(30.0, 5.0, 0.7)
    late = m.p_late_with_wait(30.0, 5.0, 0.7, 60, 45, n=20000)
    assert abs(late - 0.00863) < 2e-5
    assert none < late < 2 * none
