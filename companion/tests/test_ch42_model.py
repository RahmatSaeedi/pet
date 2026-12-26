"""Chapter 42 model tests (hand-checked closed forms)."""
import json
import math
import os

import numpy as np
import pytest

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(42, "model")
c = load(42, "common")


def test_poisson_and_return_period():
    assert abs(m.p_exceed(1e-4, 1e4) - (1 - math.exp(-1))) < 1e-15
    assert abs(m.return_period_for(m.p_exceed(1 / 475.0, 50.0), 50.0) - 475.0) < 1e-9
    # at P = 1 % over 60 a the return period is 5970 a (not 6000)
    assert abs(m.return_period_for(0.01, 60.0) - 5969.9) < 0.1


def test_gr_normalisation_and_inverse():
    beta = m.beta_of_b(0.9)
    x = np.linspace(4.5, 7.5, 200001)
    pdf = m.gr_pdf(x, beta, 4.5, 7.5)
    assert abs(np.trapezoid(pdf, x) - 1.0) < 1e-8
    u = np.array([0.1, 0.5, 0.9])
    assert np.allclose(m.gr_cdf(m.gr_inv(u, beta, 4.5, 7.5), beta, 4.5, 7.5), u)


def test_untruncated_moment_diverges_and_truncated_is_finite():
    beta = m.beta_of_b(0.85)
    assert m.mean_moment(beta, 4.5, math.inf) == math.inf
    e = m.mean_moment(beta, 4.5, 7.3)
    mm = np.linspace(4.5, 7.3, 20001)
    w = m.moment_of(mm) * m.gr_pdf(mm, beta, 4.5, 7.3)
    assert abs(np.trapezoid(w, mm) / e - 1) < 1e-6


def test_b_estimators_recover_truth_on_average():
    rng = np.random.default_rng(1)
    bs = []
    for _ in range(300):
        mg = m.gr_sample(rng, 400, 1.0, 4.45, math.inf)
        mg = np.round(mg / 0.1) * 0.1
        bs.append(m.b_aki_utsu(mg, 4.5, 0.1))
    assert abs(np.mean(bs) - 1.0) < 0.01


def test_line_source_quadrature_converges_in_x():
    src = c.FAULT
    xg, wg = m.gl(40, src["x1"], src["x2"])
    ref = float(np.sum(wg * np.exp(-np.sqrt(src["d0"] ** 2 + xg ** 2) / 30.0)) / (src["x2"] - src["x1"]))
    xg, wg = m.gl(12, src["x1"], src["x2"])
    v = float(np.sum(wg * np.exp(-np.sqrt(src["d0"] ** 2 + xg ** 2) / 30.0)) / (src["x2"] - src["x1"]))
    assert abs(v / ref - 1) < 1e-6


def test_hazard_decreases_and_converges():
    g = c.GM["pga"]
    h = [m.hazard(c.SOURCES, z, g, 24, 24) for z in (0.1, 0.3, 1.0)]
    assert h[0] > h[1] > h[2] > 0
    assert abs(m.hazard(c.SOURCES, 0.5, g, 32, 32) / m.hazard(c.SOURCES, 0.5, g, 64, 64) - 1) < 1e-8


def test_hazard_single_scenario_limit():
    # a source with a very narrow magnitude/distance spread reduces to nu * P[Y>z | m, r]
    g = c.GM["pga"]
    src = {"kind": "disk", "nu": 1.0, "b": 1.0, "m0": 6.0, "mu": 6.0001, "radius": 0.01, "h": 8.0}
    z = 0.2
    mu = float(m.gmpe_mu_ln(6.00005, 0.005, g, 8.0))
    p = m.p_gt(z, mu, g["sigma"])
    assert abs(m.hazard_source(src, z, g, 8, 8) - p) < 1e-4


def test_deaggregation_sums_to_one():
    g = c.GM["pga"]
    frac, mb, rb, eb, tot = m.deaggregate(c.SOURCES, 0.4, g, np.array([4.5, 5.5, 6.5, 7.5]), np.array([0, 20.0, 40.0, 70.0]))
    assert abs(frac.sum() - 1.0) < 1e-12 and 4.5 < mb < 7.5
    assert abs(tot - m.hazard(c.SOURCES, 0.4, g, 60, 60)) / tot < 1e-9


def test_gumbel_return_level_and_fisher():
    assert abs(m.y_of_T(100) - 4.600149) < 1e-5
    v = m.gumbel_info_inverse()
    assert abs(v[0, 0] - 1.1087) < 1e-4 and abs(v[1, 1] - 0.6079) < 1e-4 and abs(2 * v[0, 1] - 0.5140) < 1e-4


def test_gumbel_mle_recovers_parameters():
    rng = np.random.default_rng(2)
    x = 5.0 - 1.2 * np.log(-np.log(rng.random(20000)))
    loc, sc = m.gumbel_fit_mle(x)
    assert abs(loc - 5.0) < 0.05 and abs(sc - 1.2) < 0.05


def test_gev_return_level_limits_to_gumbel():
    a = m.gev_return_level(4.0, 0.5, 1e-12, 100.0)
    b = m.gev_return_level(4.0, 0.5, 0.0, 100.0)
    assert abs(a - b) < 1e-6


def test_peak_factor_and_gust():
    n = math.e ** 2 / 2  # 2 ln n = 2 (2 - ln 2)... use n = e^2: sqrt(2 ln n) = 2
    assert abs(m.peak_factor(math.e ** 2) - (2.0 + m.EULER / 2.0)) < 1e-12
    assert 3.0 < m.peak_factor(60.0) < 3.3
    assert m.avg_variance_ratio(1e-9, 4.0) == 1.0
    assert m.avg_variance_ratio(40.0, 4.0) < m.avg_variance_ratio(4.0, 4.0) < 1.0


def test_peak_of_a_process_is_not_the_largest_of_n_draws():
    r = np.random.default_rng(1).standard_normal((40000, 55)).max(axis=1).mean()
    assert abs(m.max_of_normals(55) - r) < 0.01
    assert m.peak_factor(54.5) - m.max_of_normals(54.5) > 0.7


def test_hopkinson_cranz_scaling():
    p1 = m.kg_overpressure_ratio(m.scaled_distance(100.0, 1000.0))
    p2 = m.kg_overpressure_ratio(m.scaled_distance(200.0, 8000.0))
    assert abs(p1 - p2) < 1e-12
    d = m.distance_for_overpressure(0.05, 1000.0)
    assert abs(float(m.kg_overpressure_ratio(d / 10.0)) - 0.05) < 1e-9


def test_newmark_resonance():
    dt = 0.005
    t = np.arange(0, 40, dt)
    u = m._newmark(np.sin(2 * math.pi * t), dt, 1.0, 0.05, True)
    pk = (2 * math.pi) ** 2 * np.abs(u[len(u) // 2:]).max()
    assert abs(pk - 10.0) < 0.02


def test_effective_area():
    # the worked example printed in ORNL/TM-2018/778: 250 x 75 x 30 ft, span 50 ft, cot 8.2, skid 60 ft
    assert abs(m.effective_area(250, 75, 30, 50, 8.2, 60) / 1.21e5 - 1) < 2e-3
    R = math.hypot(60, 40)
    assert abs(m.effective_area(60, 40, 20, 12, 5.0, 18.0) - ((12 + R) * 118 + 2 * 2400 * 12 / R + 2400)) < 1e-6


def test_published_ground_motion_matches_register():
    g = c.data.reg("site.gmpe_published")
    for k, v in m.ABS14.items():
        if k in g:
            assert g[k] == v, k
    # below the hinge magnitude, at r = 0: a1 + a2 (M - c1) + a3 (8.5 - M)^2 + (a4 + a5 (M - c1)) ln a6
    a = m.ABS14
    M = 6.0
    ex = a["a1"] + a["a2"] * (M - 6.75) + a["a3"] * (8.5 - M) ** 2 + (a["a4"] + a["a5"] * (M - 6.75)) * math.log(a["a6"])
    assert abs(float(m.abs14_mu_ln(M, 0.0)) - ex) < 1e-12


def test_port_pirie_gev_fit_matches_publication():
    from scipy.optimize import minimize
    P = c.PIRIE
    x = np.array(P["x_m"])
    assert len(x) == 65
    a, b = m.gumbel_fit_mle(x)
    g = minimize(m.gev_nll, [a, b, -0.01], args=(x,), method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-11, "maxiter": 5000}).x
    assert abs(g[0] - 3.875) < 6e-4 and abs(g[1] - 0.198) < 6e-4 and abs(g[2] + 0.050) < 6e-4


def test_hand_hazard_table():
    lh = load(42, "l_hand")
    assert abs(sum(r[-1] for r in lh.table(0.3)) / 9.82e-4 - 1) < 1e-3


def test_record_counts():
    x = c.flood_record()
    assert len(x) == 30 and abs(x.max() - 6.88) < 0.005 and c.FIRST_YEAR + int(np.argmax(x)) == 1998
    assert [int((x > z).sum()) for z in (4, 5, 6)] == [16, 4, 1]
    assert np.allclose(x, np.round(x, 2), atol=1e-12)  # the programs use the printed record


def test_printed_record_is_the_record():
    import re
    s = open(os.path.join(ROOT, "chapters", "42", "_42-a-goals.qmd"), encoding="utf-8").read()
    rows = [l for l in s.splitlines() if l.startswith("| $19") and l.count("|") == 12]
    got = [float(v) for l in rows for v in re.findall(r"\$(\d\.\d\d)\$", l)]
    assert len(got) == 30 and np.allclose(got, c.flood_record())


def test_ground_burst_counts_the_mass_twice():
    le = load(42, "l_explosion")
    assert abs(le.overpressure_kpa(400.0, 1000.0) - le.overpressure_kpa(400.0, 2000.0, 1.0)) < 1e-12
    f5, d, ln = le.road_rate(5.0, 26290.6, 2000.0, 1e-9, 400.0)
    assert abs(d - 666.3) < 0.2 and abs(f5 - 2.13e-6) < 1e-8
    assert le.road_rate(20.0, 26290.6, 2000.0, 1e-9, 400.0)[0] == 0.0


def test_pf_power_law_closed_form():
    zs = np.logspace(-2, 2, 4001)
    lam = 1e-3 * zs ** -3.0
    pf = m.pf_numeric(zs, lam, 1.0, 0.5)
    assert abs(pf / m.pf_power_law(3.0, 1.0, 0.5, 1e-3) - 1) < 1e-4


def test_handover_six_fields_and_tags():
    path = os.path.join(ROOT, "companion", "ch42", "expected", "handover.json")
    if not os.path.exists(path):
        pytest.skip("run companion/ch42/run_all.py first")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) >= 10
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m") and v["note"] and v["source"] and v["retrieved"], k
