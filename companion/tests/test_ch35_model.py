"""Chapter 35 model tests (hand-checked closed forms and the hand-over schema)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(35, "model")


def test_air_kerma_constant_by_hand():
    # y=2, E=0.5 MeV, mu_en/rho=0.03 cm2/g: 2/(4 pi) * 0.5*1.602e-13 * 0.003 m2/kg
    g = m.air_kerma_rate_constant(2.0, 0.5, 0.03)
    by_hand = 2.0 / (4 * math.pi) * 0.5 * 1.602176634e-13 * 0.003 * 3600.0 * 1e12
    assert abs(g / by_hand - 1) < 1e-12


def test_inverse_square():
    assert abs(m.point_rate(0.13, 100.0, 0.5) / m.point_rate(0.13, 100.0, 1.0) - 4.0) < 1e-12


def test_line_source_limits():
    # d >> L: line -> point
    g, a = 0.13, 100.0
    assert abs(m.line_rate(g, a, 0.001, 1.0) / m.point_rate(g, a, 1.0) - 1) < 1e-6
    # d -> 0: rate -> pi Gamma A/(L d)
    assert abs(m.line_rate(g, a, 1.0, 1e-6) * 1e-6 * 1.0 / (g * a * math.pi) - 1) < 1e-5


def test_integrated_dose_infinite_window():
    tau = m.tau_h(2.0)
    assert abs(m.integrated_dose(0.1, 10.0, 2.0, 1.0, 0.0, None) - 0.1 * 10.0 * tau) < 1e-12


def test_weights_sum_to_one():
    from homayoun import data
    assert abs(m.sum_weights(data.reg("icrp103.w_T")) - 1.0) < 1e-12


def test_uniform_effective_dose_equals_h():
    from homayoun import data
    assert abs(m.uniform_effective_dose(data.reg("icrp103.w_T"), 7.0) - 7.0) < 1e-12


def test_bladder_one_cycle_matches_numerical_sum():
    f, k, lam, ts, te = 0.2, 0.03, 0.006, 0.0, 120.0
    n = 200000
    h = (te - ts) / n
    num = 0.0
    for i in range(n):
        t = ts + (i + 0.5) * h
        num += f * math.exp(-lam * t) * (math.exp(-k * ts) - math.exp(-k * t)) * h
    assert abs(m.bladder_cycle(f, 1.0, k, lam, ts, te) / num - 1) < 1e-6


def test_bladder_k_to_infinity_is_physical_decay_of_f():
    # everything instantly in the bladder: A~ = f (1 - exp(-lam T))/lam
    f, lam, T = 0.3, 0.01, 100.0
    a = m.bladder_cycle(f, 1.0, 1e6, lam, 0.0, T)
    assert abs(a / (f * (1 - math.exp(-lam * T)) / lam) - 1) < 1e-4


def test_optimum_thickness_zero_derivative():
    alpha, s0, mu, c = 1e5, 0.07, 1.0, 2000.0
    t = m.optimum_thickness(alpha, s0, mu, c)
    d = c - alpha * s0 * mu * math.exp(-mu * t)
    assert abs(d) < 1e-9
    assert m.optimum_thickness(1.0, s0, mu, c) == 0.0


def test_crf_limits():
    assert abs(m.crf(1e-9, 10) - 0.1) < 1e-6
    assert abs(m.crf(0.05, 30) - 0.0650514) < 1e-6


def test_lognormal_median_is_half():
    assert abs(m.lognormal_exceed(2.0, 3.0, 2.0) - 0.5) < 1e-12
    assert m.lognormal_exceed(2.0, 3.0, 20.0) < 0.5


def test_committed_fraction_limits():
    assert abs(m.committed_fraction(1.0, 50.0) - 1.0) < 1e-12
    assert abs(m.committed_fraction(36525.0, 100.0) - 0.5) < 1e-12


def test_detection_limit_twice_critical():
    assert abs(m.detection_limit(0.03) / m.critical_level(0.03) - 2.0) < 1e-12
    assert abs(m.detect_probability(m.critical_level(0.03), 0.03) - 0.5) < 1e-12


def test_handover_six_fields_and_tags():
    p = os.path.join(ROOT, "companion", "ch35", "expected", "handover.json")
    h = json.load(open(p, encoding="utf-8"))
    assert len(h) >= 10
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
    # tags authored: the two NIST keys (a), the ICRP keys (b), everything else m
    assert h["nist.mu_en_rho_air.0p5MeV"]["tag"] == "a"
    assert h["icrp103.limit.public_effective"]["tag"] == "b"
    assert "gamma.F18.air_kerma_rate_constant" not in h   # Chapter 32 owns Gamma


def test_hidden_year_of_twelve_zeros():
    z = load(35, "l_g_zeros")
    s, lc = z.setup()
    d = z.hidden_per_month(s, lc)
    assert abs(m.norm_cdf((lc - d) / s) ** 12 - 0.05) < 1e-9
    assert abs(12 * d - 0.297) < 0.001


def test_equal_spread_hides_the_largest_dose():
    p = load(35, "l_puzzle")
    z = load(35, "l_g_zeros")
    s, lc = z.setup()
    got = [p.hidden_year(s, lc, k) for k in (1, 2, 3, 6, 12)]
    assert got == sorted(got)


def test_raw_sum_is_unbiased_and_zero_rule_is_low():
    z = load(35, "l_g_zeros")
    s, lc = z.setup()
    assert z.expected_sum(0.02, 0.0, s, lc) < 12 * 0.02
    # far above the threshold no rule matters
    assert abs(z.expected_sum(1.0, lc, s, lc) - 12.0) < 1e-9


def test_effective_dose_is_not_air_kerma():
    c = load(35, "common")
    assert abs(c.effective_per_kerma() - 1.03) < 1e-9
    assert 1.2 < c.hp10_per_kerma() < 1.3


def test_patient_factor_is_chapter_32():
    c = load(35, "common")
    assert abs(c.patient_factor() - 0.621) < 0.001


def test_patient_is_not_a_point():
    nb = load(35, "near_body")
    c = load(35, "common")
    assert nb.factor(1.0) == c.patient_factor()
    f = nb.factor(0.5)
    assert abs(f - 0.445) < 0.002
    # the cached value against a short run with another seed
    v = nb.simulate(50.0, n=60000, seed=99)
    assert abs(v["all"] - f) < 4 * v["se"]
    # doubling the distance from half a metre gains about 2.9, not 4
    assert 2.8 < 4 * f / nb.factor(1.0) < 2.95


def test_working_day_uses_the_factor_of_each_distance():
    wf = load(35, "workflow")
    nb = load(35, "near_body")
    near = sum(x[3] for x in wf.per_task() if x[0] not in ("assay", "inject"))
    far = sum(x[3] for x in wf.per_task(dist_scale=2.0) if x[0] not in ("assay", "inject"))
    assert abs(near / far - 4 * nb.factor(0.5) / nb.factor(1.0)) < 1e-9


def test_shared_noise_hides_more():
    z = load(35, "l_g_zeros")
    s, lc = z.setup()
    got = [z.hidden_correlated(q, s, lc) for q in (0.0, 0.5, 0.9, 1.0)]
    assert got == sorted(got)
    assert abs(got[0] - 12 * z.hidden_per_month(s, lc)) < 1e-3
    assert abs(got[3] - 12 * m.detection_limit(s)) < 1e-9


def test_section_share_changes_the_wall():
    ao = load(35, "alara_opts")
    rows, alpha, _ = ao.options()
    best = lambda cons: min((o for o in rows if o["indiv_mSv"] <= cons),
                            key=lambda o: o["annual"] + alpha / 1000.0 * o["S_pmSv"])["name"]
    assert best(3.0) == "A" and best(0.9) == "B"
