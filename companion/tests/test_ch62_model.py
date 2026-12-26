"""Chapter 62: every formula against a hand calculation, and the hand-over schema."""
import json
import math

import pytest

from homayoun.chapters import load

c = load(62, "common")
m = load(62, "model")


def test_cpm_small_network():
    t = [("a", 10, []), ("b", 20, ["a"]), ("c", 5, ["a"]), ("d", 8, ["b", "c"])]
    res, L, _ = m.cpm(t)
    assert L == 38
    assert res["c"]["TF"] == 15 and res["b"]["TF"] == 0


def test_chain_length_is_422():
    assert m.cpm(c.TASKS)[1] == pytest.approx(422.0)


def test_project_slip_is_excess_over_float():
    t = [("a", 10, []), ("b", 20, ["a"]), ("c", 5, ["a"]), ("d", 8, ["b", "c"])]
    assert m.project_length_with(t, "c", 22) - 38 == 7.0       # 22 - 15
    assert m.project_length_with(t, "c", 10) - 38 == 0.0


def test_normal_cdf_values():
    assert m.Phi(0.0) == pytest.approx(0.5)
    assert m.Phi(1.0) == pytest.approx(0.8413447460685429)


def test_expected_lateness_hand():
    # z = 0.5, sigma 10: 10 (phi(0.5) - 0.5 (1 - Phi(0.5)))
    phi = math.exp(-0.125) / math.sqrt(2 * math.pi)
    assert m.expected_lateness(40, 45, 10) == pytest.approx(10 * (phi - 0.5 * (1 - m.Phi(0.5))), rel=1e-12)


def test_contract_optimum_formula():
    k, rho, s = 2.0, 0.5, 1.5
    assert m.best_share(k, rho, s) == pytest.approx(1 / (1 + k * rho * s * s))


def test_annuity_ten_years_eight_percent():
    assert m.annuity_factor(0.08, 10) == pytest.approx(6.710081, abs=1e-6)


def test_breakeven_make_buy():
    assert m.breakeven_Q(30.0, 0.5, 10.0, 1.5, 6.0) == pytest.approx(26.0)


def test_price_ratio_rule():
    s = m.score_price_ratio([100.0, 110.0, 125.0])
    assert s[0] == pytest.approx(100.0) and s[2] == pytest.approx(80.0)


def test_zero_defect_bound_and_rule_of_three():
    assert m.upper_bound(45, 0, 0.05) == pytest.approx(1 - 0.05 ** (1 / 45), rel=1e-9)
    assert 3.0 / 45 > m.upper_bound(45, 0, 0.05)


def test_acceptance_probability_binomial():
    # c = 0: (1 - p)^n
    assert m.accept_prob(10, 0, 0.1) == pytest.approx(0.9 ** 10)


def test_interface_pairs_and_groups():
    assert m.pairs(8) == 28 and m.pairs(24) == 276
    assert m.group_interfaces(24, 6) == pytest.approx(51.0)
    assert m.best_groups_continuous(24) == pytest.approx((24 * 24 / 2) ** (1 / 3))


def test_poisson_spares():
    mu = 1.08
    assert m.pois_pmf(0, mu) == pytest.approx(math.exp(-mu))
    # the shelf has a spare iff fewer than S replenishments are outstanding: P(K < S) = cdf(S - 1)
    assert m.min_spares(mu, 0.95) + 1 == 4
    assert m.pois_cdf(3, mu) == pytest.approx(0.97571, abs=1e-5)


def test_compound_poisson_variance():
    pmf = m.compound_pmf(1.08, 0.015, 3, kmax=60)
    mean = sum(k * p for k, p in enumerate(pmf))
    var = sum((k - mean) ** 2 * p for k, p in enumerate(pmf))
    assert mean == pytest.approx(1.08 + 3 * 0.015, rel=1e-9)
    assert var == pytest.approx(1.08 + 9 * 0.015, rel=1e-9)


def test_shared_cause_joint_is_above_product_of_marginals():
    items, T0 = c.ITEMS, c.DL["due_days"]
    q, D = c.CC["q_shock"], c.CC["shock_days"]
    assert m.p_all_common(items, T0, q, D) > m.p_all_product_of_marginals(items, T0, q, D)


def test_handover_schema():
    handover = load(62, "handover")
    d = handover.build()
    assert len(d) >= 25
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] == "m", k
        assert v["note"].strip() and v["source"].strip() and v["retrieved"].strip(), k
        assert math.isfinite(v["value"]), k


# --------------------------------------------------------------- v5 rewrite
pz = load(62, "l_puzzle")


def test_puzzle_shared_harbour_raises_all_on_time_and_the_tail():
    a, b = pz.world(**pz.BASE, harbour=False), pz.world(**pz.BASE, harbour=True)
    assert a["all"] == pytest.approx(0.9 ** 10, abs=1e-6)
    assert b["all"] == pytest.approx(0.95 * b["p_open"] ** 10 + 0.05 * b["p_closed"] ** 10, abs=1e-6)
    assert b["all"] > a["all"] and b["many"] > 10 * a["many"]
    for w in (a, b):
        assert w["earlier"] > w["merged"] > w["one"] > w["all"]


@pytest.mark.parametrize("q", [0.01, 0.2, 0.5, 0.9])
def test_mixture_never_below_product_of_records(q):
    a, b = [0.99, 0.8, 0.7], [0.4, 0.5, 0.1]
    joint = (1 - q) * math.prod(a) + q * math.prod(b)
    rec = math.prod((1 - q) * x + q * y for x, y in zip(a, b))
    assert joint >= rec


def test_example_1_two_letters():
    def length(d):
        return m.cpm([(n, t + d.get(n, 0), p) for n, t, p in c.TASKS])[1]
    both = {"vdesign": 25, "b_design": 6, "b_make": 25}
    assert length({"b_design": 6, "b_make": 25}) - 422 == 21
    assert length(both) - 422 == 25
    assert length(both) - length({**both, "manufacture": -20}) == 4


def test_early_order_together_beats_item_by_item():
    LL = c.LL
    late = [max(0.0, LL["freeze_day"] + i[4] - LL["need_day"]) for i in LL["items"]]
    cost = [i[1] * LL["carry_rate_per_year"] * LL["freeze_day"] / 365 + i[2] * i[3] for i in LL["items"]]

    def total(E):
        return 0.12 * max([late[i] for i in range(5) if i not in E], default=0.0) + sum(cost[i] for i in E)
    alone = {i for i in range(5) if 0.12 * late[i] > cost[i]}
    assert alone == {0, 2} and total(alone) > total(set()) == pytest.approx(9.6)


# --------------------------------------------------------------- round two
sh = load(62, "l_shape")


def test_answer_in_days_and_for_an_exponential_delay():
    F = sh.SHAPES["exponential"]
    i, h = sh.world(F, **sh.BASE, harbour=False), sh.world(F, **sh.BASE, harbour=True)
    assert i["earlier"] == pytest.approx((1 - 0.1 * math.exp(-21 / 20)) ** 10, abs=1e-5)
    assert h["earlier"] == pytest.approx(0.789, abs=5e-4) and h["earlier"] > h["merged"] > h["one"]
    n, k = sh.world(m.Phi, **sh.BASE, harbour=False), sh.world(m.Phi, **sh.BASE, harbour=True)
    assert k["margin"] - n["margin"] == pytest.approx(6.02, abs=0.01)
    assert k["over30"] > n["over30"] and h["over30"] < i["over30"]      # the sign depends on the shape


def test_every_shape_has_mean_zero_and_sd_one():
    for F in sh.SHAPES.values():
        h, mean, sq = 0.01, 0.0, 0.0
        for j in range(20000):
            t = (j + 0.5) * h
            up, lo = 1 - F(t), F(-t)
            mean += (up - lo) * h
            sq += 2 * t * (up + lo) * h
        assert mean == pytest.approx(0.0, abs=2e-3)
        assert sq == pytest.approx(1.0, abs=0.02)


def test_life_cost_starts_at_the_opening_and_tie_rate():
    assert c.OPEN_YEARS * 365 == pytest.approx(302)
    assert c.life_cost(3, 0.0) == pytest.approx(103 + 20 * 6.10)
    r = m.solve_bisect(lambda x: c.life_cost(3, x) - c.life_cost(1, x), 0.0, 0.5)
    assert r == pytest.approx(0.0981, abs=1e-4)


def test_blind_spot_second_audit_makes_the_share_worse():
    b, g = m.pass_unfit(0.2, 0.7, 1.0, 0.1, 1)
    b2, g2 = m.pass_unfit(0.2, 0.7, 1.0, 0.1, 2)
    assert b == b2 == pytest.approx(0.06) and b2 / (b2 + g2) > b / (b + g)


def test_clean_random_sample_speaks_for_its_own_lot():
    a, b = m.beta_params(0.05, 0.20)
    assert a / (a + b + 45) == pytest.approx(0.2 / 49)
    assert m.betabinom_cdf(0, 45, a, b) > 5 * 0.95 ** 45


def test_shortest_way_finds_the_cheapest_set():
    LL = c.LL
    late = [max(0.0, LL["freeze_day"] + i[4] - LL["need_day"]) for i in LL["items"]]
    cost = [i[1] * LL["carry_rate_per_year"] * LL["freeze_day"] / 365 + i[2] * i[3] for i in LL["items"]]
    o = sorted((i for i in range(5) if late[i] > 0), key=lambda i: -late[i])
    for day in (0.05, 0.12, 0.31, 0.40):
        def total(E):
            return day * max([late[i] for i in range(5) if i not in E], default=0.0) + sum(cost[i] for i in E)
        every = min(total({i for i in range(5) if s >> i & 1}) for s in range(32))
        assert min(total(set(o[:k])) for k in range(len(o) + 1)) == pytest.approx(every)
