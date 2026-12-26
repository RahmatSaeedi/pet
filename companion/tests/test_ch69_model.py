"""Chapter 69: every formula against a hand calculation, and the hand-over schema."""
import json
import math
import os

import numpy as np
import pytest

from homayoun.chapters import load

c = load(69, "common")
m = load(69, "model")
z = load(69, "l_eighty")

HERE = os.path.dirname(os.path.abspath(__file__))


def test_normal_cdf_and_inverse():
    assert m.Phi(0.0) == pytest.approx(0.5)
    assert m.Phi(1.0) == pytest.approx(0.8413447460685429)
    assert m.Phiinv(0.8) == pytest.approx(0.8416212335729143, rel=1e-12)


def test_rollup_is_a_product_of_two_multipliers():
    r = m.rollup([("a", 2.0), ("b", 3.0), ("c", 5.0)], 0.12, 0.05)
    assert r["base"] == pytest.approx(10.0 * 1.12 * 1.05)
    assert r["owner"] == pytest.approx(0.05 * 11.2)


def test_escalation_mid_year_hand():
    f = m.escalation_factor([0.2, 0.5, 0.3], 0.03)
    assert f == pytest.approx(0.2 * 1.03 ** 0.5 + 0.5 * 1.03 ** 1.5 + 0.3 * 1.03 ** 2.5)


def test_lognormal_band_returns_its_band():
    sg, med = m.lognormal_from_band(-0.15, 0.20, 0.80)
    z = m.Phiinv(0.9)
    assert med * math.exp(-z * sg) == pytest.approx(0.85)
    assert med * math.exp(z * sg) == pytest.approx(1.20)
    assert m.p_exceed_estimate(med, sg) > 0.5


def test_expected_overrun_zero_sigma_limit():
    # a nearly certain cost 5 percent above budget costs 0.05 of the budget
    assert m.expected_overrun_ratio(1.05, 1e-4) == pytest.approx(0.05, abs=1e-4)


def test_power_law_exact_data_recovers_exponent():
    s = np.array([50.0, 100.0, 200.0, 400.0])
    fit = m.ols_loglog(s, 2.0 * (s / 100.0) ** 0.6)
    assert fit["n"] == pytest.approx(0.6, abs=1e-12)
    assert m.scale_cost(3.0, 100.0, 200.0, 0.6) == pytest.approx(3.0 * 2 ** 0.6)


def test_comonotone_sum_p80_equals_sum_of_p80():
    rng = np.random.default_rng(1)
    meds, sds = [3.6, 4.8], [0.15, 0.25]
    T = m.sample_lines(rng, meds, sds, 1.0, 400000).sum(axis=1)
    q, se = m.quantile_batches(T, 0.8, 20)
    z = m.Phiinv(0.8)
    exact = sum(v * math.exp(s * z) for v, s in zip(meds, sds))
    assert abs(q - exact) < 5 * se


def test_annuity_ten_years_eight_percent():
    assert m.annuity(0.08, 10) == pytest.approx(6.710081, abs=1e-6)
    assert m.crf(0.08, 10) == pytest.approx(1 / 6.710081, abs=1e-8)


def test_pv_and_real_rate_and_sinking():
    assert m.pv(1.0, 0.05, 40) == pytest.approx(0.14204568230027764)
    assert m.real_rate(0.05, 0.02) == pytest.approx(1.05 / 1.02 - 1)
    assert m.sinking_over_liability(0.05, 40) == pytest.approx(0.05 / (1.05 ** 40 - 1))


def test_levelized_toy_by_hand():
    costs, units = [100.0, 20.0, 20.0, 20.0, 20.0], [0.0, 10.0, 10.0, 10.0, 10.0]
    pvc = 100 + 20 * m.annuity(0.10, 4)
    pvu = 10 * m.annuity(0.10, 4)
    assert m.levelized(costs, units, 0.10) == pytest.approx(pvc / pvu)
    assert m.levelized(costs, units, 0.10) > sum(costs) / sum(units)


def test_cost_per_dose_matches_chapter_5():
    assert m.cost_per_dose(14.0, 2.2, 45.0, 20, 0.08, 4310) == pytest.approx(886.28, abs=0.01)


def test_delivered_fraction_hand():
    f = m.delivered_per_eob(35.0, 0.65, 1.5, 109.77)
    assert f == pytest.approx(0.65 * 2 ** (-35.0 / 109.77) * 2 ** (-90.0 / 109.77))


def test_allocation_adds_back():
    parts = m.allocate(10.0, [0.5, 0.3, 0.2])
    assert sum(parts) == pytest.approx(10.0) and parts[0] == pytest.approx(5.0)


def test_chain_length_is_422():
    net = m.Net(c.M62C.TASKS)
    assert float(net.lengths(net.dur[None, :])[0][0]) == pytest.approx(422.0)


def test_triangular_and_pert_means_and_variances():
    assert m.tri_mean(85, 100, 160) == pytest.approx(115.0)
    assert m.pert_mean(85, 100, 160) == pytest.approx((85 + 400 + 160) / 6)
    assert m.pert_var(85, 100, 160) == pytest.approx((75 / 6) ** 2)


def test_expected_delay_hand():
    assert m.expected_delay(np.array([400.0, 430.0, 450.0]), 422.0) == pytest.approx((0 + 8 + 28) / 3)


def test_one_step_lattice_by_hand():
    V0, K, T, sg, rf, dl = 12.0, 11.0, 1.0, 0.3, 0.03, 0.05
    u = math.exp(sg)
    d = 1 / u
    p = (math.exp((rf - dl) * T) - d) / (u - d)
    eu = math.exp(-rf * T) * (p * max(V0 * u - K, 0) + (1 - p) * max(V0 * d - K, 0))
    assert m.crr(V0, K, T, sg, rf, dl, 1, False)[0] == pytest.approx(eu)
    assert m.crr(V0, K, T, sg, rf, dl, 1, True)[0] >= eu


def test_lattice_converges_to_black_scholes():
    args = (15.5, 14.0, 3.0, 0.3, 0.03, 0.10185)
    assert m.crr(*args, 800, False)[0] == pytest.approx(m.bs_call(*args), abs=5e-4)


def test_discounted_age_replacement_limit():
    # at a vanishing rate the equivalent cost rate is expected cost per cycle over expected cycle length
    R = math.exp(-1.0)
    exact = (R + 5.0 * (1 - R)) / (1000.0 * (1 - R))
    val = m.disc_age_eac(1000.0, 1000.0, 1.0, 1.0, 5.0, 1e-9)
    assert val == pytest.approx(exact, rel=1e-3)


def test_irr_has_zero_npv():
    fl = [-8.0] + [1.2] * 20
    assert m.npv(fl, m.irr(fl)) == pytest.approx(0.0, abs=1e-9)


def test_register_group_and_nea_tag():
    reg = c.data.reg("econ69.rates")
    assert (reg["low"], reg["mid"], reg["high"]) == (0.05, 0.07, 0.08)
    e = c.data.entry("econ69.nea_example")
    assert e["tag"] == "b"


def test_handover_schema_and_tags():
    path = os.path.join(os.path.dirname(HERE), "ch69", "expected", "handover.json")
    h = json.load(open(path, encoding="utf-8"))
    assert len(h) >= 30
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m"), k
        for f in ("note", "source", "retrieved"):
            assert v[f], (k, f)
        assert isinstance(v["value"], float)
    bases = {k.split(".at_rate_")[-1] for k in h if ".at_rate_" in k}
    assert bases <= {"ch68", "ch43", "ch5"}


# ---- the chapter's puzzle (l_eighty.py)

def test_puzzle_dates_limits():
    lo, hi = 0.8 ** 10, 0.8
    assert z.all_kept(0.8, 10, 0.0) == pytest.approx(lo, rel=1e-6)
    vals = [z.all_kept(0.8, 10, r) for r in (0.0, 0.3, 0.6, 0.9)]
    assert vals == sorted(vals) and lo - 1e-9 <= vals[0] and vals[-1] < hi
    assert z.all_kept(0.8, 10, 1.0) == pytest.approx(hi, abs=1e-6)


def test_puzzle_pencil_four_numbers():
    # two items, 8 (p 0.8) or 11 (p 0.2), envelope 10
    p = {8: 0.8, 11: 0.2}
    money = sum(p[a] * p[b] for a in p for b in p if a + b <= 20)
    both = sum(p[a] * p[b] for a in p for b in p if a <= 10 and b <= 10)
    assert money == pytest.approx(0.96) and both == pytest.approx(0.64)


def test_puzzle_common_cause_moves_money_down_and_date_up():
    m0, d0 = z.base(0.0, 60000, 1)[:2]
    m6, d6 = z.base(0.6, 60000, 1)[:2]
    assert m0 > m6 > 0.8 > d6 > d0


# ------------------------------------------------------------------ round two: the hand rules and the second ways
def test_announced_day_each_cost_on_its_side():
    """Finishing AFTER the announced day costs 2000 a day, finishing BEFORE it 1000: the day is the 2/3 quantile."""
    late, early = c.DLY["standby_Mcu_per_d"] * 1e6, c.DLY["early_cost_Mcu_per_d"] * 1e6
    assert (late, early) == (pytest.approx(2000.0), pytest.approx(1000.0))
    # three equally likely finishing days, by hand: 440, 450, 480
    T = np.array([440.0, 450.0, 480.0])
    cost = lambda d: (late * np.maximum(T - d, 0) + early * np.maximum(d - T, 0)).mean()
    assert cost(450) == pytest.approx((10 * early + 30 * late) / 3)
    x = np.sort(np.random.default_rng(3).lognormal(math.log(450), .09, 200001))
    grid = np.arange(400.0, 550.0, 0.5)
    best = grid[np.argmin([(late * np.maximum(x - d, 0) + early * np.maximum(d - x, 0)).mean() for d in grid])]
    assert best == pytest.approx(np.quantile(x, late / (late + early)), abs=0.6)
    assert best > np.median(x)          # the dearer side is the late one, so the day moves later, not earlier


def test_hand_rules_on_the_new_cases_of_the_lessons():
    ls_ = load(69, "l_lessons")
    mu, sd, M, S_, q = ls_.money80([5.0] * 4, [.3] * 4)
    assert (mu[0], sd[0]) == (pytest.approx(5.23, abs=.005), pytest.approx(1.605, abs=.005))
    assert q == pytest.approx(23.6, abs=.05)
    assert ls_.money80([5.0] * 4, [.3] * 4, 0.3)[4] == pytest.approx(24.6, abs=.05)
    one, zz, day, alone = ls_.date80(100, .2, 3)
    assert (one, zz) == (pytest.approx(.928, abs=.0005), pytest.approx(1.46, abs=.005))
    assert (day, alone) == (pytest.approx(134, abs=.5), pytest.approx(118, abs=.5))
    assert ls_.date80(100, .25, 10)[2] == pytest.approx(165, abs=.5)


def test_mean_over_the_common_cause_gives_the_day():
    ls_ = load(69, "l_lessons")
    g = np.linspace(-8, 8, 4001)
    w = np.exp(-g * g / 2) / math.sqrt(2 * math.pi) * (g[1] - g[0])
    pg = np.array([ls_.pg(x, .3) for x in g])
    assert float((pg * w).sum()) == pytest.approx(.8, abs=1e-6)         # every task still 80 per cent
    assert float((pg ** 10 * w).sum()) == pytest.approx(z.all_kept(.8, 10, .3), abs=1e-6)


def test_wide_robustness_row_turns_when_poor_envelopes_are_allowed():
    good = z.random_cases(60, 4000, 11)
    poor = z.random_cases(60, 4000, 11, levels=(0.50, 0.95))
    assert good[2] > .95 and poor[0] < .85 and poor[2] < .95
    assert poor[1] == good[1] == 1.0                                     # a theorem cannot fail


def test_stored_second_ways_agree_with_the_simulation():
    v = json.load(open(os.path.join(os.path.dirname(HERE), "ch69", "expected", "valid.json"), encoding="utf-8"))
    assert v["sec_money_03"] == pytest.approx(v["puz_money_03"], abs=.002)
    assert v["sec_money_0"] == pytest.approx(v["puz_money_0"], abs=.001)
    assert v["sec_contin_p80"] == pytest.approx(v["contin_p80"], abs=5 * v["contin_p80_se"])
    # same mean and spread, another shape: the 80 per cent day moves by at most two days
    assert abs(v["twin_p80_pert"] - v["dist_p80_pert"]) < 2 and abs(v["twin_p80_tri"] - v["dist_p80_tri"]) < 2
