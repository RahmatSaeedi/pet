"""Numbers of the lessons of Chapter 40, lesson by lesson, from the register
group ch40 (teaching values) and the model. Output: expected/lessons.txt"""
import common as c
from common import Report, m


def ladder():
    v = c.reg("instrument_ladder")
    return [(n, t, m.rev_count(v["plant_life_years"], t))
            for n, t in zip(v["levels"], v["revision_interval_years"])]


# [start: chain]
def chain():
    """One chain of n links, each right in the share p of such cases."""
    v = c.reg("chain_links")
    p, n = v["reference_p"], v["reference_n"]
    return [(k, m.chain_product([p] * k), m.chain_bonferroni([p] * k))
            for k in (1, 2, 4, 8, n, 20)]
# [end: chain]


def main():
    r = Report()
    r.line("c-ladder: revisions in 40 years")
    for n, t, k in ladder():
        r.kv(f"  {n}, every {t} a", k, ".1f")
    s = c.reg("stage_maturity")
    r.line("c-stages: share of the evidence in hand, and what each stage adds")
    for n, x, d in zip(s["stages_en"], s["maturity"], m.increments(s["maturity"])):
        r.line(f"  {n:<14}{x:6.2f}{d:7.2f}")
    r.line("e-chain: links, product, lower bound for any dependence")
    for k, a, b in chain():
        r.line(f"  {k:3d}{a:8.4f}{b:8.4f}")
    for ps in ([.95, .95, .70], [.95, .95, .85], [.99, .99, .70], [.95, .95, 0.0]):
        r.line(f"  {ps}: product {m.chain_product(ps):.4f}, "
               f"bound {m.chain_bonferroni(ps):.4f}, weakest {m.chain_weakest(ps):.2f}")
    r.kv("p each of 12 links needs for 0.90", 0.9 ** (1 / 12), ".4f")
    r.kv("nine links, product", m.chain_product([.95] * 9), ".3f")
    r.kv("nine links, lower bound", m.chain_bonferroni([.95] * 9), ".2f")
    r.kv("gain of the weak link (0.85/0.70)", .85 / .70, ".3f")
    r.kv("gain of the two strong links", (.99 / .95) ** 2, ".3f")
    r.line("e-case: two supports, each wrong with 0.2")
    r.kv("independent: at least one right", m.redundant_support([.8, .8]), ".3f")
    r.kv("half of the errors shared: both wrong", 0.5 * 0.2 + (0.5 * 0.2) ** 2, ".3f")
    r.kv("all shared", 0.8, ".2f")
    d = c.reg("defence")
    r.kv("three levels, independent", m.levels_fail_independent(d["q"], 3), ".2e")
    r.kv("two levels, beta 0.1", m.levels_fail_beta(d["q"], 2, 0.1), ".4e")
    r.kv("three levels, beta 0.1", m.levels_fail_beta(d["q"], 3, 0.1), ".4e")
    r.kv("two supports of 0.8 when the activity is 1.2 times: answer over truth", 1 / 1.2, ".2f")
    r.line("k-graded: H, d*, left-over")
    g = c.reg("graded")
    for h in g["hazard_index"]:
        x = m.rigor_optimum(h, g["k_per_unit"], g["cost_per_unit"])
        r.line(f"  {h:5d}{x:8.3f}")
    r.line("f-olc: four errors, fractions of the distance normal to limit")
    v = c.reg("margin")
    q = [v[k] for k in ("analysis", "instrument", "drift")]     # scatter, both ways
    t = [v["response"]]                                          # a delay: one way
    z = 1.645
    r.kv("scatter, in squares", m.allowance_rss(q), ".4f")
    r.kv("scatter in squares, plus the delay", m.allowance(q, t), ".4f")
    r.kv("scatter moving together (r = 1), plus the delay", m.allowance_linear(q + t), ".4f")
    r.kv("r = 0.5 between the three, plus the delay", m.allowance_correlated(q, 0.5) + t[0], ".4f")
    r.kv("5 %: independent, 1.645 sd, plus the delay", m.allowance(q, t, z), ".4f")
    r.kv("5 %: together, 1.645 sd, plus the delay", z * m.allowance_linear(q) + t[0], ".4f")
    r.kv("share of the largest square", q[0] ** 2 / sum(x * x for x in q), ".3f")
    r.kv("largest halved", m.allowance([q[0] / 2] + q[1:], t), ".4f")
    r.kv("instrument and drift halved", m.allowance([q[0]] + [x / 2 for x in q[1:]], t), ".4f")
    r.kv("delay halved", m.allowance(q, [t[0] / 2]), ".4f")
    r.kv("instrument and drift together, rest in squares", m.allowance([q[0], q[1] + q[2]], t), ".4f")
    r.kv("setting if normal = 0, limit = 1, linear", 1 - m.allowance_linear(q + t), ".3f")
    r.kv("setting, squares plus the delay", 1 - m.allowance(q, t), ".3f")
    w = c.reg("review")
    r.line("g-review: rounds")
    x = float(w["first_round_questions"])
    six = 0
    for i in range(1, 7):
        r.line(f"  round {i}: {x:7.1f}")
        six += round(x)
        x *= w["residual_fraction"]
    r.kv("sum of the six rounds, whole questions", six, "d")
    for q0, rho in ((200, .35), (400, .175)):
        x, seq = float(q0), []
        while round(x) >= 1:
            seq.append(round(x))
            x *= rho
        r.line(f"  start {q0}, share {rho}: {seq}, {len(seq)} rounds, {sum(seq)} questions")
    h = six * w["hours_per_question"]
    r.kv("hours for the six rounds", h, "d")
    r.kv("months with the reviewers of the register", 12 * h / (w["reviewers"] * w["hours_per_reviewer_year"]), ".1f")
    r.kv("total of all rounds", m.review_total(400, .35), ".1f")
    r.kv("total over first round", 1 / .65, ".4f")
    r.kv("the same with 0.7 left", 1 / .3, ".3f")
    r.line("g-inspect: random sample")
    r.kv("10 joints, 5 % bad: all look good", 0.95 ** 10, ".3f")
    for f in (.02, .05, .10):
        n = m.sample_for_detection(f, .95)
        r.kv(f"n for 95 %, share {f}", n, "d")
    r.kv("all 59 good if the share is 0.05", 0.95 ** 59, ".4f")
    r.kv("upper bound after 59 good", 1 - .05 ** (1 / 59), ".4f")
    r.kv("rule of three", 3 / 59, ".4f")
    r.kv("upper bound after 10 good", 1 - .05 ** .1, ".3f")
    r.kv("of 100 with 5 bad: n for 95 %", m.sample_finite(100, 5, .95), "d")
    r.kv("  44 give", m.detect_finite(100, 5, 44), ".4f")
    r.kv("  45 give", m.detect_finite(100, 5, 45), ".4f")
    for N in (300, 600):
        r.kv(f"of {N} with 5 % bad: n for 95 %", m.sample_finite(N, N // 20, .95), "d")
    r.kv("one bad in the sample: n that still rejects 5 %", m.sample_with_one_bad(.05, .95), "d")
    r.kv("two inspections of 30: each, both", m.detect_probability(.05, 30), ".3f")
    r.kv("  together", m.detect_probability(.05, 60), ".3f")
    k = c.reg("nonconformance")
    r.line("g-mgmt: expected cost of one nonconformance")
    r.kv("half caught at every stage", m.expected_cost(k["relative_cost"], k["catch_probability"]), ".1f")
    st = [k["strong_design_catch"]] + k["catch_probability"][1:]
    r.kv("0.8 caught in design", m.expected_cost(k["relative_cost"], st), ".1f")
    t = c.reg("modification")
    hs = [a * b for a, b in zip(t["share"], t["review_hours"])]
    r.line("h-mod: hours of review")
    r.kv("hours per change, mean", sum(hs), ".1f")
    r.kv("hours a year", sum(hs) * t["changes_per_year"], ".0f")
    r.kv("share of the major changes", hs[2] / sum(hs), ".3f")
    for nm, s, x in zip(("minor", "significant", "major"), t["share"], hs):
        r.line(f"  {nm:<12}{s * t['changes_per_year']:7.1f} changes {x * t['changes_per_year']:8.0f} h")
    r.kv("hours not spent if a tenth of the major ones is written as significant",
         t["major_screened_as_moderate"] * t["share"][2] * t["changes_per_year"]
         * (t["review_hours"][2] - t["review_hours"][1]), ".0f")
    import wall as W
    wl = W.wall()["f"]
    r.kv("one more sheet multiplies the dose by (16 over 15)", wl[16] / wl[15], ".3f")
    p = c.reg("psr")
    R, a, lam = p["review_cost"], p["cost_per_change_year"], p["changes_per_year"]
    r.line("h-interval: cost a year")
    for T in (3, 5, 8, 10, 15, 20):
        r.line(f"  T={T:3d}: {R / T:6.1f} + {a * lam * T / 2:5.1f} = {m.psr_cost_rate(T, R, a, lam):6.1f}")
    ts = m.psr_optimum(R, a, lam)
    r.kv("T*", ts, ".3f")
    r.kv("cost at T*", m.psr_cost_rate(ts, R, a, lam), ".2f")
    r.save("companion/ch40/expected/lessons.txt")


if __name__ == "__main__":
    main()
