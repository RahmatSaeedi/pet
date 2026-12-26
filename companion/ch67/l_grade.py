r"""Lessons c-why, c-sets, c-categ: work shared by consequence, and a grade near its border."""
import math

import numpy as np

import common as c
import model as m

G, C = c.GR, c.CA


def best_steps(w, n, kind, tau, E, st):
    """Give the next small step of work to the grade where it removes most per unit of work."""
    e, left = [0.0] * len(w), E
    while left > 1e-9:
        g = max(range(len(w)), key=lambda g: w[g] * (m.left_law(kind, e[g], tau) - m.left_law(kind, e[g] + st, tau)))
        s = min(st, left / n[g])
        e[g] += s
        left -= s * n[g]
    return e


def left_total(w, n, kind, tau, e):
    return sum(n[g] * w[g] * m.left_law(kind, e[g], tau) for g in range(len(w)))


def sweep(K=1000, gap=(5, 100)):
    rng = np.random.default_rng(c.MC["seed"])
    ratio, rough, prop, kept, top = [], 0, 0, [], 0
    for _ in range(K):
        w = [1000.0]
        for _j in range(2):
            w.append(w[-1] / rng.uniform(*gap))
        n = [int(rng.integers(1, 8)), int(rng.integers(5, 25)), int(rng.integers(30, 120))]
        kind = ["exp", 1, 2][rng.integers(3)]
        E = sum(n) * rng.uniform(0.3, 4)
        e = best_steps(w, n, kind, 1.0, E, 0.05)
        a = left_total(w, n, kind, 1.0, [E / sum(n)] * 3)
        b = left_total(w, n, kind, 1.0, e)
        ww = [x * math.exp(rng.normal(0, math.log(3))) for x in w]
        d = left_total(w, n, kind, 1.0, best_steps(ww, n, kind, 1.0, E, 0.05))
        s = sum(x * y for x, y in zip(w, n))
        p = left_total(w, n, kind, 1.0, [x * E / s for x in w])
        ratio.append(a / b)
        rough += d < a
        prop += p < a
        kept.append((a - d) / (a - b))
        top += n[0] * e[0] > E / 2
    return np.quantile(ratio, [.05, .5, .95]), rough / K, prop / K, np.quantile(kept, [.05, .5]), (min(ratio), max(ratio))


if __name__ == "__main__":
    r = c.Rep()
    w, n, tau = G["w"], G["n"], G["tau"]
    r.line(f"weights {w}, numbers {n}, tau {tau}; what remains = n w exp(-e/tau)")
    for E in G["E_total"]:
        e, mu, act = m.allocate(w, n, tau, E)
        eu = m.uniform_alloc(n, E)
        r.line(f"E {E:g}: best {[round(x, 1) for x in e]}, left {m.exposure(w, n, tau, e):.1f}; equal {eu[0]:.2f} each, "
               f"left {m.exposure(w, n, tau, eu):.1f}; ratio {m.exposure(w, n, tau, eu) / m.exposure(w, n, tau, e):.2f}; "
               f"share of work on grade one {n[0] * e[0] / E:.3f}, two {n[1] * e[1] / E:.3f}, three {n[2] * e[2] / E:.3f}")
    r.line("halving form: a step of work h = tau ln 2 halves what remains; h = " + f"{tau * math.log(2):.2f}")
    # hand example of the lesson: 3 documents 64, 8, 1; six hours, each halves
    ww, k = [64, 8, 1], [0, 0, 0]
    steps = []
    for _ in range(6):
        g = max(range(3), key=lambda g: ww[g] / 2 ** k[g] / 2)
        steps.append((g + 1, ww[g] / 2 ** k[g] / 2))
        k[g] += 1
    r.line(f"hand example 64, 8, 1; six hours: steps {steps}, hours {k}, left {sum(a / 2 ** b for a, b in zip(ww, k))}, "
           f"equal split left {sum(a / 4 for a in ww)}, all on the first left {64 / 64 + 9}")
    q, ro, pr, ke, mm = sweep()
    r.line("1000 cases: three laws, weights (5 to 100 times between neighbours), numbers, budget varied; wrong weights NOT sorted")
    r.kv("equal / best, smallest and largest", " ".join(f"{x:.1f}" for x in mm))
    r.kv("equal / best, 5, 50, 95 per cent", " ".join(f"{x:.1f}" for x in q))
    r.kv("weights wrong by a factor 3: better than equal", ro)
    r.kv("share of the gain kept, 5 and 50 per cent", " ".join(f"{x:.2f}" for x in ke))
    r.kv("work in proportion to weight better than equal", pr)
    for gap in ((2, 5), (1.2, 5)):
        q2, ro2, _, ke2, _ = sweep(4000, gap)
        r.line(f"neighbouring grades {gap[0]} to {gap[1]} times apart, 4000 cases: wrong weights better than equal {ro2:.3f}, gain kept 5 per cent {ke2[0]:.2f}")
    q3, ro3, _, ke3, _ = sweep(20000)
    r.line(f"5 to 100 times apart, 20000 cases: better than equal {ro3:.4f}, gain kept 5 per cent {ke3[0]:.3f}")
    r.line()
    gs = c.SE["grade_sets"]
    r.line(f"lists of {[len(x) for x in gs]} duties, items {n}: {m.element_instances(gs, n)} of {8 * sum(n)}, "
           f"share {m.element_instances(gs, n) / (8 * sum(n)):.4f}; faulty draft: {m.nested_violations([gs[0], gs[1], c.SE['faulty_set_g3']])}")
    r.save(c.out("l_grade"))

    r = c.Rep()
    s = c.SIG_CAT
    r.line(f"border 1, uncertainty factor 3, sigma = ln 3 = {s:.4f}")
    r.table(["true index", "P(below the border)"], [[x, m.Phi((0 - math.log(x)) / s)] for x in (0.5, 1.0, 1.5, 2.0, 3.0, 6.1, 10.0)],
            [".1f", ".3f"])
    r.kv("true index with 5 per cent below", math.exp(1.6448536 * s), ".2f")
    for x in (0.5, 0.2, 0.16, 0.1):
        r.kv(f"estimate {x}: P(true above 1)", 1 - m.Phi(-math.log(x) / s), ".3f")
    for cu in (5.0, 20.0, 50.0):
        r.kv(f"best factor, cost {cu:g} to 1", m.best_k(cu, 1.0, s), ".2f")
    for f in (2.0, 5.0):
        r.kv(f"best factor, 20 to 1, uncertainty factor {f:g}", m.best_k(20, 1.0, math.log(f)), ".2f")
    # what is known of the population before the estimate: ln I normal with median 0.05 and spread factor f
    for f in C["pop_spread"]:
        t2 = math.log(f) ** 2
        wt = t2 / (t2 + s * s)
        sd = math.sqrt(wt) * s
        p = m.Phi((wt * math.log(.5) + (1 - wt) * math.log(C["pop_median"])) / sd)
        z = 1.6683911939470795
        r.line(f"population median {C['pop_median']}, spread factor {f}: estimate 0.5 gives P(true above 1) {p:.3f}; "
               f"best factor 20 to 1 {1 / math.exp((-z * sd - (1 - wt) * math.log(C["pop_median"])) / wt):.2f}")
    rows = []
    for k in C["k_values"]:
        u, o = m.misgrade_rates(C["edges"], s, k, C["c_lo"], C["c_hi"])
        rows.append([k, u, o, 20 * u + o])
    r.table(["factor", "too low", "too high", "20 u + o"], rows, ["g", ".4f", ".4f", ".3f"])
    src = c.EB["sources"]
    r.line(f"three documents {src}: sum {sum(src):.2f}, P(sum's true index above 1) {1 - m.Phi(-math.log(sum(src)) / s):.3f}")
    r.save(c.out("l_categ"))
