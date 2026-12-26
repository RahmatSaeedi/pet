"""Chapter 64 model tests: every formula checked against a hand calculation, and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(64, "model")


def test_zero_failure_bound_hand():
    # 1 - 0.05^(1/59) = 1 - exp(ln 0.05 / 59) = 1 - exp(-0.050774) = 0.04951
    assert abs(m.zero_fail_bound(59, 0.95) - (1 - math.exp(math.log(0.05) / 59))) < 1e-15
    assert abs(m.zero_fail_bound(59, 0.95) - 0.0495) < 5e-5
    assert abs(m.cp_upper(0, 20, 0.95) - m.zero_fail_bound(20, 0.95)) < 1e-12


def test_sample_size_for_bound():
    assert m.n_for_bound(0.05, 0.95, 0) == 59
    assert m.n_for_bound(0.10, 0.95, 0) == 29
    assert m.n_for_bound(0.05, 0.95, 1) == 93


def test_cp_upper_one_failure():
    # k = 1, n = 20: P(X <= 1 | p) = (1-p)^20 + 20 p (1-p)^19 = 0.05
    p = m.cp_upper(1, 20, 0.95)
    assert abs((1 - p) ** 20 + 20 * p * (1 - p) ** 19 - 0.05) < 1e-9


def test_hypergeometric():
    # P(none of 2 defectives in 3 of 5) = C(3,3)/C(5,3) = 1/10
    assert abs(m.hyper_p_none(5, 2, 3) - 0.1) < 1e-15
    assert abs(m.hyper_detect(5, 2, 3) - 0.9) < 1e-15
    assert m.hyper_upper_M(120, 120, 0, 0.95) == 0


def test_bayes_qualification():
    # prior .5, pass probs .9 and .5 -> posterior .9/(.9+.5) = .642857
    a = m.posterior_competent(0.5, 0.1, 0.5, 1)
    assert abs(a - 0.9 / 1.4) < 1e-15


def test_units_at_risk_hand():
    # h = 3, p = 1: onsets at units 1,2,3 build 3,2,1 units -> mean 2 = (3+1)/2
    assert abs(m.units_at_risk(3, 1.0) - 2.0) < 1e-15
    # h = 3, p = 0.5: 2 + 3 * 0.5 / 0.5 = 5
    assert abs(m.units_at_risk(3, 0.5) - 5.0) < 1e-15


def test_escape_mixture():
    ps = [0.5, 0.5]
    assert abs(m.escape_indep(ps) - 0.25) < 1e-15
    # q = 0.2, factor 0 -> 0.8 * 0.25 + 0.2 * 1
    assert abs(m.escape_cc(ps, 0.2, 0.0) - (0.8 * 0.25 + 0.2)) < 1e-15
    # averaging first underestimates the escape (the function (1-p)^n is convex in p)
    assert m.escape_avg_first(ps, 0.2, 0.25) < m.escape_cc(ps, 0.2, 0.25)


def test_pod_and_survivors():
    assert abs(m.pod_lognormal(2.0, 2.0, 0.35) - 0.5) < 1e-15
    assert abs(m.a_at_pod(2.0, 0.35, 0.9) - 2.0 * math.exp(1.2815515655 * 0.35)) < 1e-6
    mu, sx = 0.0, 0.6
    cl = m.survivors_closed(mu, sx, 2.0, 0.35)
    nu = m.survivors_numeric(mu, sx, 2.0, 0.35)
    assert abs(cl - nu) < 1e-9
    # hand: 1 - Phi((0 - ln 2)/sqrt(0.36 + 0.1225))
    assert abs(cl - (1 - m.Phi(-math.log(2) / math.sqrt(0.4825)))) < 1e-15


def test_repeat_never_better_than_independent():
    mu, sx = 0.0, 0.6
    rep = m.escape_repeat_shared(mu, sx, 2.0, math.sqrt(0.35 ** 2 - 0.25 ** 2), 0.25)
    nai = m.escape_repeat_naive(mu, sx, 2.0, 0.35)
    one = m.survivors_closed(mu, sx, 2.0, 0.35)
    assert nai < rep < one


def test_tolerance_factors():
    # sigma known: z_(0.95) + z_(0.95)/sqrt(n) = 1.644854 (1 + 1/sqrt(n))
    assert abs(m.k_known_sigma(0.05, 0.95, 4) - 1.644854 * 1.5) < 1e-5
    # unknown sigma is always larger, and tends to the known value as n grows
    assert m.k_unknown_sigma(0.05, 0.95, 6) > m.k_known_sigma(0.05, 0.95, 6)
    assert abs(m.k_unknown_sigma(0.05, 0.95, 4000) - m.k_known_sigma(0.05, 0.95, 4000)) < 0.02


def test_required_margin_and_acceptance():
    z = m.zq(0.95)
    assert abs(m.required_margin_sigmas(0.05, 0.95, 0.90, 4) - (z + (z + m.zq(0.9)) / 2)) < 1e-12
    mult = m.required_margin_sigmas(0.05, 0.95, 0.90, 6)
    assert abs(m.accept_prob(mult, 0.05, 0.95, 6) - 0.90) < 1e-9
    # a population exactly at the limit (fractile = f_ck) passes with probability 1 - conf
    assert abs(m.accept_prob(z, 0.05, 0.95, 6) - 0.05) < 1e-9


def test_scatter_and_required_mean():
    # halving sigma halves the required margin
    a = m.required_margin_sigmas(0.05, 0.95, 0.9, 6) * 6.0
    b = m.required_margin_sigmas(0.05, 0.95, 0.9, 6) * 3.0
    assert abs(a / b - 2.0) < 1e-12
    assert m.fraction_below(3.0, 3.0) == m.Phi(-1.0)


def test_guard_band_limits():
    # no measurement error -> no false accept, no false reject
    pa, fa, fr = m.accept_probs(3.0, 1.5, 0.01, 3.0)
    assert abs(pa - (1 - m.p_out(3.0, 1.5))) < 1e-3
    assert fa < 1e-3 and fr < 1e-3
    # a guard band trades false accepts for false rejects
    a0 = m.accept_probs(3.0, 1.5, 0.6, 3.0)
    a1 = m.accept_probs(3.0, 1.5, 0.6, 2.4)
    assert a1[1] < a0[1] and a1[2] > a0[2]


def test_records_arithmetic():
    assert abs(m.complete_file(0.985, 6) - 0.985 ** 6) < 1e-15
    assert abs(m.chain_intact(8, 0.004) - 0.996 ** 8) < 1e-15
    # beta-binomial with rho -> 0 tends to independent
    assert abs(m.bb_p_none_incomplete(20, 0.08, 1e-9) - 0.92 ** 20) < 1e-6
    # clustering raises P(all complete) and lowers detection
    assert m.bb_p_none_incomplete(400, 0.0867, 0.2) > m.bb_p_none_incomplete(400, 0.0867, 0.0)
    assert m.audit_n_for_detection(0.0867, 0.05, 0.95) > m.audit_n_for_detection(0.0867, 0.0, 0.95)


def test_pchart_limits_hand():
    lcl, ucl = m.p_limits(0.04, 100)
    assert abs(ucl - (0.04 + 3 * math.sqrt(0.04 * 0.96 / 100))) < 1e-15
    assert lcl == 0.0                     # 0.04 - 0.0588 < 0
    # exact false alarm: counts >= 10
    assert abs(m.signal_prob(0.04, 100, lcl, ucl) - (1 - m.binom_cdf(9, 100, 0.04))) < 1e-15


def test_rework_hand():
    t = m.rework_counts(200, 0.06, 0.15, 2, 0.35)
    assert abs(t["D"] - 12.0) < 1e-12
    assert abs(t["attempts"] - 12.0 / 0.85) < 1e-12
    assert abs(t["retests"] - 3 * 12.0 / 0.85) < 1e-12
    assert abs(t["metal_kg"] - 0.35 * 12.0 / 0.85) < 1e-12


def test_lot_flow_limits():
    # a gate that samples every item behaves like screening everything
    fl = m.lot_flow(50, 0.1, 50, 1.0, 0.0, 2, 0.3)
    assert abs(fl["p_reject"] - 1.0) < 1e-12 and abs(fl["residual_defects"]) < 1e-12


def test_handover_six_fields():
    p = os.path.join(ROOT, "companion", "ch64", "expected", "handover.json")
    d = json.load(open(p, encoding="utf-8"))
    assert len(d) >= 25
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
    vals = [round(v["value"], 6) for v in d.values()]
    assert len(set(vals)) == len(vals)


def test_two_walls():
    # the bound of the lesson, by counting; and by hand for a lot of ten
    assert m.at_most_left(120, 20, 0) == 15 and m.at_most_left(120, 60, 2) == 7
    assert m.at_most_left(120, 40, 0) == 7 and m.at_most_left(120, 80, 2) == 4 and m.at_most_left(120, 40, 1) == 10
    assert m.at_most(10, 4, 0) == 4                      # C(6,4)/C(10,4) = 1/14 >= 0.05 > C(5,4)/C(10,4)
    assert abs(m.seen_or_fewer(0, 10, 4, 4) - 1 / 14) < 1e-15
    assert abs(m.seen_or_fewer(0, 120, 15, 20) - m.hyper_p_none(120, 15, 20)) < 1e-12


def test_rule_wrong_at_most_once_in_twenty():
    from fractions import Fraction
    from math import comb
    U = [m.at_most(30, 10, k) for k in range(11)]
    for M in range(31):
        bad = sum(Fraction(comb(M, k) * comb(30 - M, 10 - k), comb(30, 10)) for k in range(11) if k <= M and U[k] < M)
        assert bad < Fraction(1, 20)


def test_missing_eye():
    # one bad piece in the lot, everything measured, seen with 0.7: not seen with 0.3
    assert abs(m.seen_or_fewer(0, 5, 1, 5, 0.7) - 0.3) < 1e-15
    assert m.at_most(120, 20, 0, 0.7) > m.at_most(120, 20, 0)
    assert abs(m.two_looks(0.7, 1.0) - 0.7) < 1e-15 and abs(m.two_looks(0.7, 0.0) - 0.91) < 1e-15


def test_crossing_of_two_mixes():
    x = m.crossing(40.0, 8.0, 37.0, 3.0)
    assert abs(x - 35.2) < 1e-12 and abs((x - 40) / 8 - (x - 37) / 3) < 1e-12


def test_second_look_limits():
    one, ind, rep, _ = m.large_left(0.51, 0.35, 2.0, 2.5, 0.4, 0.6, 4.0)
    assert ind < rep < one
    assert abs(m.large_left(1e-6, 0.35, 2.0, 2.5, 0.4, 0.6, 4.0)[2] / ind - 1) < 1e-3


def test_plan_decided_after_the_result():
    # small walls, every outcome counted by hand loops: 6 pieces, 2 measured, 2 more to the wall with the larger bound
    from itertools import combinations
    N, n, x = 6, 2, 2
    U1, U2 = [m.at_most(N, n, k) for k in range(n + 1)], [m.at_most(N, n + x, k) for k in range(n + x + 1)]

    def wall(M):
        # (finds, false now, chance false after x more), one row per sample
        out = []
        for s in combinations(range(N), n):
            k = sum(i < M for i in s)
            rest = [i for i in range(N) if i not in s]
            more = list(combinations(rest, x))
            later = sum(U2[k + sum(i < M for i in t)] < M for t in more) / len(more)
            out.append((k, U1[k] < M, later))
        return out
    worst = 0.0
    for A in range(N + 1):
        for B in range(N + 1):
            a, b = wall(A), wall(B)
            ok = 0.0
            for k, f0, f1 in a:
                for j, g0, g1 in b:
                    ok += (1 - f1) * (1 - g0) if U1[k] - k >= U1[j] - j else (1 - f0) * (1 - g1)
            worst = max(worst, 1 - ok / len(a) / len(b))
    assert abs(m.plan_errors(N, n, N, n, x)[0][0] - worst) < 1e-12


def test_whole_grids():
    # C(4,2)/C(12,2) = 1/11 for eight bad grids, C(3,2)/C(12,2) = 1/22 for nine
    assert m.grids_bound(12, 2) == 8


def test_common_part_of_two_methods():
    a = (0.51, 0.35, 2.0, 2.5, 0.4, 0.6, 4.0)
    assert abs(m.two_methods_common(0.0, *a) / m.large_left(0.51, 0.35, 2.0, 2.5, 0.4, 0.6, 4.0)[3] - 1) < 1e-4
    same = m.two_methods_common(1.0, 0.51, 0.35, 2.0, 2.0, 0.35, 0.6, 4.0)      # one method twice, all in common
    assert abs(same / m.large_left(0.51, 0.35, 2.0, 2.5, 0.4, 0.6, 4.0)[2] - 1) < 1e-3
