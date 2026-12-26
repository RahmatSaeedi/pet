r"""Hand-calculation tests for companion/ch63/model.py.  Each expected value is worked on paper in the comment."""
import math

from homayoun.chapters import load

m = load(63, "model")


def test_escape_two_checks():
    # q(1-pb)^2 + (1-q)(1-p)^2 = 0.1*0.81 + 0.9*0.16 = 0.081 + 0.144 = 0.225
    assert abs(m.escape_mix(0.6, 0.1, 0.1, 2) - 0.225) < 1e-12
    # (1-pbar)^2 + cov with pbar = 0.55: 0.2025 + 0.1*0.9*0.25 = 0.2025 + 0.0225
    assert abs((1 - m.mean_catch(0.6, 0.1, 0.1)) ** 2 + m.catch_cov(0.6, 0.1, 0.1) - 0.225) < 1e-12


def test_beta_floor():
    assert abs(m.escape_beta(0.6, 0.1, 100) - 0.1) < 1e-12


def test_capture():
    assert m.lincoln(30, 24, 12) == 60.0
    assert abs(m.chapman(30, 24, 12) - (31 * 25 / 13 - 1)) < 1e-12   # 775/13 - 1 = 58.6154
    # cv^2 = (1-30/60)(1-24/60)/12 = 0.5*0.6/12 = 0.025 ; se = 60*sqrt(0.025) = 9.4868
    assert abs(m.se_delta(30, 24, 12) - 60 * math.sqrt(0.025)) < 1e-12
    assert abs(m.chapman(7, 8, 3) - (8 * 9 / 4 - 1)) < 1e-12        # 17


def test_closure():
    assert abs(m.closing_factor(0.55, 0.15) - (1 - 0.55 * 0.85)) < 1e-12   # 0.5325
    assert abs(m.total_finds(40, 0.15) - 40 / 0.85) < 1e-12
    # R_k = 40 * 0.5325^k ; k=5 -> 1.713 <= 2 and k=4 -> 3.216 > 2
    assert m.rounds_to(40, 2, 0.55, 0.15) == 5
    assert abs(m.new_share(0.55, 1.0) - 0.55) < 1e-12


def test_set_cover_small():
    sets = [{1, 2}, {2, 3}, {3, 4}, {1, 4}]
    assert m.exact_cover(sets, 4)[0] == 2
    assert m.fragile(sets, (0, 2), 4) == [1, 2, 3, 4]


def test_bool_mul():
    A = [[1, 0], [0, 1]]
    B = [[0, 1], [1, 1]]
    assert m.bool_mul(A, B) == B


def test_stale():
    # time fraction 1 - exp(-0.05*2) = 0.0951626 for any delay law
    assert abs(m.p_stale(0.05, 2.0) - (1 - math.exp(-0.1))) < 1e-12
    assert abs(m.rtau_from_p(0.02) - 0.0202027) < 1e-6
    # cap: E[min(D,T)] = 2 (1 - exp(-0.5)) = 0.786938 ; p = 1 - exp(-0.0393469)
    assert abs(m.tau_eff(2.0, 1.0) - 2 * (1 - math.exp(-0.5))) < 1e-12
    # one holder: E[max] = tau (H_1) = tau ; two holders: tau (1 + 1/2) = 1.5 tau
    assert abs(m.mean_max_delay(1, 2.0) - 2.0) < 1e-12
    assert abs(m.mean_max_delay(2, 2.0) - 3.0) < 1e-12
    # capped, k = 1: integral of exp(-t/tau) over [0, T] = tau (1 - exp(-T/tau))
    assert abs(m.mean_max_delay(1, 2.0, 1.0) - 2 * (1 - math.exp(-0.5))) < 1e-6
    # interrupt probability r tau / (1 + r tau) = 0.1 / 1.1
    assert abs(m.p_interrupt(0.05, 2.0) - 0.1 / 1.1) < 1e-12


def test_merge_overlap():
    # two branches of 2 files each from N=4: P(no overlap) = C(2,2)/C(4,2) = 1/6
    assert abs(m.p_no_overlap(4, 2, 2) - 1 / 6) < 1e-12
    assert abs(m.n_eff([0.5, 0.5]) - 2.0) < 1e-12


def test_pair_counts():
    assert m.pair_count(10) == 180 and m.triple_count(10) == 960


def test_graph():
    nodes = ["a", "b", "c"]
    A = m.adjacency(nodes, [("a", "b"), ("b", "c")])
    assert m.reach_set(A, 0) == {1, 2}
    assert m.walks_matrix(A, 2)[0][2] == 1
    assert abs(m.spectral_radius([[0, 1], [1, 0]]) - 1.0) < 1e-9


def test_extinction_hand():
    # k=2, p=0.75: s = (1/4 + 3s/4)^2 -> 9 s^2 - 10 s + 1 = 0 -> s = 1/9 or 1 ; the smaller root is the answer
    assert abs(m.extinction_prob(2, 0.75) - 1 / 9) < 1e-6


def test_dlog():
    f = lambda a, b: a * b ** 2
    assert abs(m.dlog(f, 1, (3.0, 5.0)) - 2.0) < 1e-6


def test_rounding():
    assert m.round_to(2.5, 0) == 3 and m.trunc_to(2.9, 0) == 2
    assert m.float32_spacing(1000.0) == 2.0 ** (9 - 23)


def test_uniform_sum():
    # one uniform on [-1,1]: P(S<=0.5)=0.75 ; two uniforms on [-1,1]: P(S<=0)=0.5
    assert abs(m.sum_uniform_cdf(0.5, [1.0]) - 0.75) < 1e-12
    assert abs(m.sum_uniform_cdf(0.0, [1.0, 1.0]) - 0.5) < 1e-12
    # two: P(S<=1) = 1 - (2-1)^2/8 = 0.875
    assert abs(m.sum_uniform_cdf(1.0, [1.0, 1.0]) - 0.875) < 1e-12
    assert abs(m.sigma_uniform_sum([3.0]) - math.sqrt(3.0)) < 1e-12


def test_completeness_and_levels():
    assert abs(m.p_all_complete(0.999, 100) - 0.999 ** 100) < 1e-15
    assert abs(m.m_for_p(0.5, 0.25) - 2.0) < 1e-12
    needs = {"b": ["a"], "c": ["a"], "d": ["b", "c"]}
    assert m.topo_levels(["a", "b", "c", "d"], needs) == {"a": 1, "b": 2, "c": 2, "d": 3}
    assert m.count_linear_extensions(["a", "b", "c", "d"], needs) == 2


def test_clash_expectation():
    # C(3,2) * 8 * 0.001 = 3 * 0.008
    assert abs(m.expected_clashes(3, 0.001) - 0.024) < 1e-12
    assert abs(m.clash_probability(0.0, 7, 7) - 0.5) < 1e-12


def test_chapman_moments_one_item():
    # N=1, e1=e2=1/2.  Outcomes (n1,n2,m) each with probability 1/4:
    # (0,0,0)->0, (0,1,0)->1, (1,0,0)->1, (1,1,1)->(2*2)/2-1=1.  mean 3/4, E[x^2] 3/4, var 3/4-9/16=3/16.
    mean, sd, skew, kurt, kept = m.chapman_moments(1, 0.5, 0.5)
    assert abs(mean - 0.75) < 1e-12 and abs(sd - math.sqrt(3.0 / 16.0)) < 1e-12 and abs(kept - 1.0) < 1e-12


def test_sd_se_normal_limit():
    # kappa = 0 gives sd * sqrt(2/(4n)) = sd / sqrt(2n); kappa = 7 gives sqrt(9/2) times that
    assert abs(m.sd_se(10.0, 0.0, 50) - 10.0 / math.sqrt(100.0)) < 1e-12
    assert abs(m.sd_se(10.0, 7.0, 50) - 10.0 * math.sqrt(9.0 / 200.0)) < 1e-12


def test_random_cover_exact_coupon_collector():
    # N=2 requirements, one distinct requirement per activity: E[T] = 1 + 2 = 3, Var = 0 + (1/2)/(1/2)^2 = 2
    mean, sd, frac = m.random_cover_exact(2, 1)
    assert abs(mean - 3.0) < 1e-12 and abs(sd - math.sqrt(2.0)) < 1e-12
    # N=2, s=2: the first activity covers both
    assert m.random_cover_exact(2, 2)[0] == 1.0


def test_min_pairwise_tests_published_values():
    # C(N-1, floor(N/2)-1): N=4 -> 3, N=5 -> 4, N=6 -> 10, N=8 -> 35 options; so minima for k=2..10
    assert [m.min_pairwise_tests(k) for k in (2, 3, 4, 5, 6, 10, 11, 20, 35, 36)] == [4, 4, 5, 6, 6, 6, 7, 8, 8, 9]
    T, kk = m.katona_tests(6)
    assert kk == 10 and m.covered_t(T, kk, 2) == m.pair_count(kk) == 180
    assert m.min_tests_bruteforce(3) == 4


def test_review_two_kinds():
    # 100 faults, 10 between; two checks 0.6/0.1: in 90*0.16 = 14.4, between 10*0.81 = 8.1
    assert abs(100 * m.escape_mix(0.6, 0.1, 0.1, 2) - 22.5) < 1e-12


def test_editions_that_fit():
    # B1 fits A1 only, B2 fits A2 only, C1 and C3 fit B1, C2 fits B2: of 12 sets three fit, not the newest
    fits = {"B": {1: {"A": [1]}, 2: {"A": [2]}}, "C": {1: {"B": [1]}, 2: {"B": [2]}, 3: {"B": [1]}}}
    good, tot = m.fitting_sets(["A", "B", "C"], [2, 2, 3], fits)
    assert tot == 12 and len(good) == 3 and {"A": 2, "B": 2, "C": 3} not in good
    assert [(a, b) for a, _, b, _ in m.misfits({"A": 2, "B": 2, "C": 3}, fits)] == [("C", "B")]


def test_spread_on_a_diamond():
    # a -> b, c -> d with 0.4 per arrow: P(d) = 1 - (1 - 0.16)^2 = 0.2944; the paths add up to 0.32
    nodes, edges = ["a", "b", "c", "d"], [("a", "b"), ("a", "c"), ("b", "d"), ("c", "d")]
    P, dist = m.spread_exact(nodes, edges, 0.4, "a")
    assert abs(P["d"] - 0.2944) < 1e-12 and abs(sum(dist) - 1) < 1e-12 and abs(dist[0] - 0.36) < 1e-12
    assert abs(sum(k * x for k, x in enumerate(dist)) - (0.8 + 0.2944)) < 1e-12
    assert sum(0.4 ** (len(x) - 1) for x in m.simple_paths(nodes, edges, "a", "d")) - 0.32 < 1e-12


def test_clash_list_symmetry():
    # gaps spread evenly around zero: of the pairs on the list at margin 0 as many are false as are missed
    fl, al, hit = m.clash_list(2.0, -60.0, 60.0, 9.9, 0.0)
    assert abs(fl - 120) < 1e-9 and abs(al - 120) < 1e-6 and abs((fl - hit) - (al - hit)) < 1e-6
    # each part is density * s / sqrt(2 pi)
    assert abs((fl - hit) - 2 * 9.9 / math.sqrt(2 * math.pi)) < 1e-6


def test_handover_schema():
    import json
    import os
    p = os.path.join(os.path.dirname(m.__file__), "expected", "handover.json")
    for k, v in json.load(open(p, encoding="utf-8")).items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] == "m" and v["note"] and v["source"] and v["retrieved"], k
