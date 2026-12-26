"""Chapter 1 model: hand-checked tests (pure functions only)."""
import math
import os
import sys

import numpy as np
import pytest

from homayoun.chapters import load  # noqa: E402

m = load(1, "model")


def test_epi_by_hand():
    ind = [m.Indication("x", 10.0, 0.5, 2.0), m.Indication("y", 20.0, 0.1, 1.0)]
    rows = m.epi_scans(1e6, ind)
    # 10 * 10*0.5*2 = 100 ; 10 * 20*0.1*1 = 20
    assert rows[0][1] == pytest.approx(100.0)
    assert rows[1][1] == pytest.approx(20.0)


def test_capacity_floor():
    # 10 h * 60 * 0.9 / 30 = 18 slots per scanner
    assert m.capacity_per_day(2, 10, 0.9, 30) == 36
    # 10 h * 60 * 0.85 / 30 = 17.0 -> 17
    assert m.capacity_per_day(1, 10, 0.85, 30) == 17


def test_logistic_limits():
    assert m.logistic(0.0, 100.0, 1000.0, 0.5) == pytest.approx(100.0)
    assert m.logistic(100.0, 100.0, 1000.0, 0.5) == pytest.approx(1000.0, rel=1e-6)


def test_triangular_sampling_mean_and_bounds():
    u = np.linspace(0.0005, 0.9995, 20000)
    x = m.tri_sample(0.4, 0.6, 0.9, u)
    assert x.min() >= 0.4 and x.max() <= 0.9
    assert x.mean() == pytest.approx(m.tri_mean(0.4, 0.6, 0.9), rel=1e-3)
    # CDF at the mode equals (c-a)/(b-a)
    assert np.mean(x <= 0.6) == pytest.approx(0.4, abs=1e-3)


def test_triangular_rejects_bad_params():
    with pytest.raises(ValueError):
        m.tri_sample(0.5, 0.4, 0.9, 0.3)


def test_batch_sum_equals_geometric():
    times = m.schedule(30.0, 8, 25.0)
    a = m.batch_need(times, 300.0, 0.0, 109.77, eta_post=0.95)
    g = m.batch_need_geometric(8, 30.0, 25.0, 300.0, 0.0, 109.77, eta_post=0.95)
    assert a == pytest.approx(g)


def test_batch_one_half_life():
    # one patient one half-life after EOS needs twice the activity
    assert m.batch_need([110.0], 100.0, 0.0, 110.0) == pytest.approx(200.0)


def test_batch_rejects_injection_before_eos():
    with pytest.raises(ValueError):
        m.batch_need([5.0], 100.0, 10.0, 110.0)


def test_geometric_limits():
    assert m.batch_need_geometric(5, 0.0, 0.0, 1.0, 0.0, 100.0) == pytest.approx(5.0)
    assert m.batch_need_geometric(1, 0.0, 30.0, 1.0, 0.0, 100.0) == pytest.approx(1.0)


def test_overfill_and_split():
    assert m.overfill_factor(110.0, 110.0) == pytest.approx(2.0)
    alloc, tot, s_act, s_need = m.dispatch_split([1.0, 1.0], [0.0, 110.0], 110.0)
    assert alloc == pytest.approx([1.0, 2.0])
    assert tot == pytest.approx(3.0)
    assert s_act[1] == pytest.approx(2 / 3)
    assert s_need[1] == pytest.approx(0.5)


def test_yield_conversion_roundtrip():
    dc = m.to_decay_corrected(0.5, 110.0, 110.0)
    assert dc == pytest.approx(1.0)
    assert m.to_non_decay_corrected(dc, 110.0, 110.0) == pytest.approx(0.5)


def test_equivalent_minutes_by_hand():
    lam = math.log(2) / 109.77
    assert m.equivalent_minutes(0.6, 109.77) == pytest.approx(0.01 / (lam * 0.6))


def test_poisson_day_by_hand():
    # mean 2, capacity 2: P(N>2) = 1 - e^-2 (1 + 2 + 2) = 1 - 5 e^-2
    p, ex, p90, p95 = m.poisson_day(2.0, 2)
    assert p == pytest.approx(1 - 5 * math.exp(-2))
    # E[max(N-2,0)] = E[N] - 2 + P(N=0)*2 + P(N=1)*1 = 2 - 2 + 2e^-2 + 2e^-2
    assert ex == pytest.approx(4 * math.exp(-2), rel=1e-9)
    assert p90 >= 2 and p95 >= p90


def test_kingman_limits():
    # M/M/1 (ca2 = cs2 = 1): W_q = rho/(1-rho) * service, exact
    assert m.kingman_wait(0.5, 1, 1, 10.0) == pytest.approx(10.0)
    assert m.kingman_wait(0.0, 1, 1, 10.0) == 0.0
    with pytest.raises(ValueError):
        m.kingman_wait(1.0, 1, 1, 10.0)


def test_binding_and_little():
    assert m.binding_constraint({"a": 30, "b": 22, "c": 40}) == ("b", 22)
    assert m.little(5.0, 1.0) == pytest.approx(5.0)


def test_decay_numbers_by_hand():
    les = load(1, "lessons")
    # T = 1 min: lambda = ln2 per min; 1 Bq -> N = 1 / (ln2/60) atoms
    lm, ls, f1, f60, n, g = les.decay_numbers(1.0, 1.0, 18.0)
    assert lm == pytest.approx(math.log(2))
    assert f1 == pytest.approx(0.5)
    assert f60 == pytest.approx(2.0 ** -60)
    assert n == pytest.approx(60.0 / math.log(2))


def test_triangular_mean_is_centroid():
    # numerical integral of x f(x) equals (a+b+c)/3
    a, c, b = 0.85, 1.0, 1.2
    x = np.linspace(a, b, 200001)
    f = np.where(x <= c, 2 * (x - a) / ((b - a) * (c - a)),
                 2 * (b - x) / ((b - a) * (b - c)))
    assert np.trapezoid(f, x) == pytest.approx(1.0, abs=1e-6)
    assert np.trapezoid(x * f, x) == pytest.approx(m.tri_mean(a, c, b), abs=1e-6)


def test_geometric_four_patients_by_hand():
    # lesson sec-ch01-g-batch: 4 patients every 30 min, first 45 min after EOS
    th = 109.77
    a = m.batch_need_geometric(4, 45.0, 30.0, 0.25, 0.0, th, 0.931)
    q = math.exp(math.log(2) / th * 30)
    hand = 0.25 / 0.931 * math.exp(math.log(2) / th * 45) * (1 + q + q * q + q ** 3)
    assert a == pytest.approx(hand)
