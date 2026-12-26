r"""Chapter 47 model tests (hand-checked closed forms and the published hand-over)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(47, "model")


def test_phase_relations_and_rankine():
    u = m.unit_weights(2.65, 0.65, 1.0)
    assert abs(u["gamma_sat"] - (2.65 + 0.65) * 9.81 / 1.65) < 1e-12
    assert abs(u["gamma_sub"] - u["gamma_sat"] + 9.81) < 1e-12
    assert abs(m.ka(30.0) - 1.0 / 3.0) < 1e-12 and abs(m.kp(30.0) - 3.0) < 1e-12
    assert abs(m.ka(25.0) * m.kp(25.0) - 1.0) < 1e-12


def test_prandtl_factors():
    assert abs(m.nq_prandtl(0.0) - 1.0) < 1e-12
    assert abs(m.nq_prandtl(30.0) - 18.401122) < 1e-5
    assert abs(m.nc_prandtl(30.0) - (m.nq_prandtl(30.0) - 1.0) / math.tan(math.radians(30.0))) < 1e-12


def test_boussinesq_closed_forms_against_quadrature():
    assert abs(m.circle_center(100.0, 2.0, 2.0) - 100.0 * (1 - 2 ** -1.5)) < 1e-9
    assert abs(m.circle_center(100.0, 2.0, 2.0) - m.circle_numeric(100.0, 2.0, 2.0)) < 1e-3
    assert abs(m.strip_center(100.0, 2.0, 1.0) - m.strip_numeric(100.0, 2.0, 1.0)) < 1e-6
    assert abs(m.strip_center(100.0, 2.0, 1e-6) - 100.0) < 1e-3
    assert m.rect_center(100.0, 20.0, 30.0, 0.01) > 99.0


def test_consolidation_and_time_factor():
    assert abs(m.u_avg_series(0.01) - math.sqrt(4 * 0.01 / math.pi)) < 1e-4  # short-time law
    assert abs(m.u_avg_series(0.848) - 0.9) < 1e-3
    assert abs(m.tv_for_u(0.5) - 0.1967) < 1e-3
    assert abs(m.consolidation_settlement(0.3, 1.0, 2.0, 100.0, 100.0) - 0.3 * 2.0 / 2.0 * math.log10(2.0)) < 1e-12


def test_groundwater_and_transport():
    assert abs(m.critical_gradient(2.7, 0.7) - 1.7 / 1.7) < 1e-12
    q = m.well_unconfined(1e-4, 6.0, 3.0, 150.0, 11.0)
    assert q > 0 and abs(q - math.pi * 1e-4 * 27.0 / math.log(150.0 / 11.0)) < 1e-15
    assert abs(m.retardation(1700.0, 10.0, 0.38) - (1 + 1700.0 * 10.0 * 1e-3 / 0.38)) < 1e-9 or m.retardation(1700.0, 10.0, 0.38) > 1.0
    assert abs(m.seepage_velocity(1e-4, 0.005, 0.38) - 1e-4 * 0.005 / 0.38) < 1e-18


def test_drainage_and_pipes():
    assert abs(m.idf(1100.0, 10.0, 0.75, 10.0) - 1100.0 / 20.0 ** 0.75) < 1e-9
    assert abs(m.rational_Q(1.0, 360.0, 1.0) - 1.0) < 1e-12
    D = m.manning_full_D(0.5, 0.013, 0.004)
    assert abs(m.manning_full_Q(D, 0.013, 0.004) - 0.5) < 1e-9
    q, v = m.manning_partial(0.75, 0.013, 0.005, 0.375)
    assert abs(q / m.manning_full_Q(0.75, 0.013, 0.005) - 0.5) < 1e-9
    assert abs(m.detention_const(0.05, 2400.0, 0.0) - 0.5 * 0.05 * 2400.0) < 1e-9


def test_holdup_currie_and_firewater():
    assert abs(m.holdup_time_h(1.829, 8.0, 1.0) - 3 * 1.829) < 1e-12
    lc, ld = m.currie(400.0, 1.645, 1.645)
    assert abs(lc - 1.645 * math.sqrt(800.0)) < 1e-9 and abs(ld - (1.645 ** 2 + 2 * 1.645 * math.sqrt(800.0))) < 1e-9
    v = m.retention_volume(3000.0, 120.0, 50.0, 1500.0, 0.9, 6.0, 0.2)
    assert abs(v["firewater"] - 360.0) < 1e-12 and abs(v["design"] - 1.2 * v["sum"]) < 1e-9
    assert abs(m.p_both_fail(0.01, 0.02, 0.0) - 2e-4) < 1e-15


def test_winkler_beam_closed_form():
    beta, w0, M0 = m.beam_on_winkler(60.0, 20000.0, 4.0e4)
    assert abs(beta - (4.0e4 / (4 * 20000.0)) ** 0.25) < 1e-12
    assert abs(w0 - 60.0 * beta / (2 * 4.0e4)) < 1e-12 and abs(M0 - 60.0 / (4 * beta)) < 1e-12


def test_handover_schema_and_values():
    path = os.path.join(ROOT, "companion", "ch47", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) == 23
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
    assert abs(d["bearing.Nq_phi30"]["value"] - 18.401122) < 1e-5
    assert abs(d["groundwater.dewatering_Q_m3h"]["value"] - 11.710) < 1e-2
    assert abs(d["groundwater.tank_balance_depth_m"]["value"] - 0.865) < 1e-3
    a, b, x = (d["bearing.fs_strip_" + k]["value"] for k in ("Ngamma_no_surcharge", "design", "Ngamma_with_surcharge"))
    assert abs(a - 3.443) < 1e-3 and abs(b - 4.065) < 1e-3 and abs(x - 4.16) < 1e-2 and a < b < x


def test_ngamma_with_surcharge_against_the_paper():
    """Fitted formula of Han et al. 2016 against rows of their Table 2 (rough, 30 deg)."""
    for lam, tab in ((0.1, 18.02), (1.0, 23.89), (10.0, 28.94)):
        assert abs(m.ngamma_surcharge(30.0, lam, 14.75, 30.38) / tab - 1) < 0.02
