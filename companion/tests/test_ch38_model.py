"""Chapter 38 model tests (hand-checked closed forms)."""
import json
import math
import os

import pytest

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(38, "model")
c = load(38, "common")


def test_exponential_and_mean():
    assert abs(m.r_exp(1000.0, 1e-3) - math.exp(-1.0)) < 1e-15
    assert abs(m.weibull_mean(10000.0, 1.0) - 10000.0) < 1e-6
    # Gamma(1.4) = 0.887264...
    assert abs(m.weibull_mean(10000.0, 2.5) - 8872.6) < 0.1


def test_weibull_at_eta_is_e_inverse():
    for k in (0.5, 1.0, 2.5, 4.0):
        assert abs(m.weibull_r(5.0, 5.0, k) - math.exp(-1.0)) < 1e-12


def test_availability_and_standby():
    assert abs(m.avail_ss(40.0, 1.2) - 40.0 / 41.2) < 1e-15
    lam, T = 5e-7, 720.0
    exact, approx = m.q_mean_periodic(lam, T), m.q_mean_approx(lam, T)
    assert abs(approx - 1.8e-4) < 1e-12
    assert 0 < (approx - exact) / approx < lam * T
    # short interval: the superseded 1-(1-exp(-x))/x form is 37 % low here and
    # would pass the line above; the true relative error of lam T/2 is x/3
    T = 24.0
    x = lam * T
    exact, approx = m.q_mean_periodic(lam, T), m.q_mean_approx(lam, T)
    assert abs((approx - exact) / approx - x / 3.0) < 0.01 * x / 3.0
    assert abs(exact - 5.999976e-6) < 1e-11


def test_optimal_test_interval():
    assert abs(m.t_opt(5e-7, 0.5) - 1414.2135623730951) < 1e-9
    f = lambda T: 5e-7 * T / 2 + 0.5 / T
    t = m.t_opt(5e-7, 0.5)
    assert f(t) < f(0.9 * t) and f(t) < f(1.1 * t)


def test_beta_parallel_floor():
    q, b = 3e-3, 0.1
    u2, u3 = m.beta_parallel(q, 2, b), m.beta_parallel(q, 3, b)
    assert abs(u2 - (((1 - b) * q) ** 2 + b * q)) < 1e-18
    assert u3 < u2 and u3 > b * q


def test_two_of_three_crossover():
    r2 = lambda R: 3 * R ** 2 - 2 * R ** 3
    assert abs(r2(0.5) - 0.5) < 1e-15
    assert r2(0.7) > 0.7 and r2(0.3) < 0.3


def test_small_tree_cut_sets_and_quantification():
    mcs = m.mocus(c.SMALL_TREE, "TOP")
    assert len(mcs) == 6
    p = c.small_p()
    ex = m.exact_mcs(mcs, p)
    assert ex <= m.rare_event(mcs, p)
    assert abs(ex - m.exact_enum(c.SMALL_TREE, "TOP", p)) < 1e-15
    assert abs(ex - m.inclusion_exclusion(mcs, p)[0]) < 1e-15
    assert abs(m.rare_event(mcs, p) - 4.1369e-4) < 1e-8


def test_importance_identity():
    mcs = m.mocus(c.SMALL_TREE, "TOP")
    p = c.small_p()
    base, imp = m.importance(mcs, p)
    for e, v in imp.items():
        assert abs(base - (p[e] * v["B"] + m.exact_mcs(mcs, {**p, e: 0.0}))) < 1e-15
    assert abs(imp["CCF"]["FV"] - 0.7252) < 1e-4


def test_gamma_update_and_weight():
    a, b = m.gamma_update(1.5, 50000.0, 1, 40000.0)
    assert (a, b) == (2.5, 90000.0)
    w = 50000.0 / 90000.0
    assert abs(a / b - (w * 1.5 / 50000.0 + (1 - w) * 1 / 40000.0)) < 1e-15
    assert abs(m.grid_posterior_mean(1.5, 50000.0, 1, 40000.0, 2e-3) - a / b) < 1e-9


def test_event_tree_conserves_frequency():
    rows, psd, pd = c.end_states()
    for v in rows.values():
        assert abs(v["ok"] + v["lh"] + v["ut"] - v["f_ie"]) < 1e-15


def test_hep_not_below_execution_floor():
    hep, late = m.hep_time(90.0, 20.0, 0.7, 1e-3)
    assert hep >= 1e-3 and 0 < late < 1
    # pin the value: a wrong sigma, z-constant or Phi would pass the floor test
    assert abs(hep - 1.6814e-2) < 5e-7
    assert abs(c.hep_values()[0] - 1.6814e-2) < 5e-7


def test_handover_values_pinned():
    """The seven published hand-over values (teaching results, D-929)."""
    rows, psd, pd = c.end_states()
    assert abs(psd - 1.300998e-4) < 5e-11
    assert abs(pd["LOOP"] - 8.104654e-7) < 5e-13
    assert abs(pd["LOF"] - 4.691916e-7) < 5e-13
    assert abs(sum(v["f_ie"] for v in rows.values()) - 0.72) < 1e-12
    assert abs(sum(v["lh"] for v in rows.values()) - 4.060199e-7) < 5e-13
    assert abs(sum(v["ut"] for v in rows.values()) - 9.367187e-5) < 5e-11
    assert abs(m.t_opt(5e-7, 0.5) - 1000.0 * math.sqrt(2.0)) < 1e-9


def test_lognormal_state_of_knowledge_ratio():
    sig = math.log(3.0) / m.Z95
    assert abs(math.exp(sig ** 2) - 1.5622) < 1e-3


def test_handover_schema():
    path = os.path.join(ROOT, "companion", "ch38", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert d
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
