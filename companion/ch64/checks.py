r"""Chapter 64 checks: one quantity by two routes, with what differs.  Sampled rows print seed, number of
samples and standard error.  No row tests the invented inputs.  Raw strings only."""
import json
import os
import random
from fractions import Fraction
from math import comb, exp, log, sqrt

import common as c
import l_weld as lw
import model as m
from common import Report, ROOT

MET, NO, YES = "method yes, model no", "no: approximation of the same model", "yes"
rows, SEED = [], c.MC["seed"]


def add(key, first, second, indep, diff, n="", se=None):
    rows.append(dict(key=key, first=first, second=second, indep=indep, diff=diff, n=n, se=se, z=None if not se else diff / se))


rnd = random.Random(SEED)
T = c.MC["n_mc"]


def share(hit, val, key, first, second):
    p = hit / T
    add(key, first, second, MET, val - p, T, sqrt(p * (1 - p) / T))


# the two walls: every draw made one by one
for key, M, n, k in (("east15", 15, 20, 0), ("west9", 9, 60, 2)):
    hit = sum(sum(x < M for x in rnd.sample(range(120), n)) <= k for _ in range(T))
    share(hit, m.seen_or_fewer(k, 120, M, n), key, "counting", "draws made one by one")
# the rule is wrong at most once in twenty: every M, every sample result, exact fractions
worst = Fraction(0)
for n in (20, 40, 60):
    U = [m.at_most(120, n, k) for k in range(n + 1)]
    for M in range(121):
        bad = sum((Fraction(comb(M, k) * comb(120 - M, n - k), comb(120, n)) for k in range(n + 1) if k <= M and n - k <= 120 - M and U[k] < M), Fraction(0))
        worst = max(worst, bad)
add("rule", "claim: at most 0.05", "all 121 walls and all results, exact fractions", MET, float(worst))
# measuring error
sp, sm, tol = c.MEAS["sigma_process_mm"], .6, c.MEAS["T_mm"]
hit = 0
for _ in range(T):
    x = rnd.gauss(0, sp)
    hit += abs(x) > tol and abs(x + rnd.gauss(0, sm)) <= tol
share(hit, m.accept_probs(tol, sp, sm, tol)[1], "accept", "integral", "pieces and readings drawn")
# a slipped jig
mean, se = m.units_at_risk_mc(30, c.WP["p_catch_at_hold"], T, SEED)
add("risk", "closed form", "onset and holds drawn", MET, m.units_at_risk(30, c.WP["p_catch_at_hold"]) - mean, T, se)
# flaws: two looks of one method, and another method, at 3 mm and over all sizes
S, sh = lw.S, c.POD2["s_hidden"]
se1 = sqrt(S * S - sh * sh)
hit = 0
for _ in range(T):
    h = rnd.gauss(0, sh)
    hit += all(log(3.) + h + rnd.gauss(0, se1) < log(lw.A50) for _ in range(2))
share(hit, lw.both_miss(3., lw.RHO), "same3", "integral over the hidden factor", "flaws and looks drawn")
hit = 0
for _ in range(T):
    x = rnd.gauss(0, lw.SX)
    hit += x + rnd.gauss(0, S) < log(lw.A50)
share(hit, m.survivors_closed(0, lw.SX, lw.A50, S), "allleft", "closed form", "flaws and looks drawn")
# factor k: samples of six
k6, hit = m.k_unknown_sigma(.05, .95, 6), 0
z = m.zq(.95)
hit2 = 0
for _ in range(T):
    x = [rnd.gauss(0, 1) for _ in range(6)]
    xb = sum(x) / 6
    s = sqrt(sum((v - xb) ** 2 for v in x) / 5)
    hit += xb - k6 * s <= -z
    hit2 += xb - z * s > -z
share(hit, .95, "k6", "noncentral t distribution", "samples of six drawn")
share(hit2, m.rate_limit_above_truth(z, 6), "k1645", "noncentral t distribution", "samples of six drawn")
# factor k against a value printed by NIST (read by Chapter 17)
add("nist", "this program", "value printed by the NIST handbook", YES, m.k_unknown_sigma(.10, .99, 43) - 1.8740)
# chart
p0, n = c.NCR["p0"], c.NCR["n_sub"]
add("chart", "exact binomial, 10 or more", "normal distribution beyond three standard deviations", NO, 1 - m.binom_cdf(9, n, p0) - m.Phi(-3.))


def again(n=4_000_000):
    """Every sampled row once more: twenty times as many draws, an own fresh seed for each row."""
    import numpy as np
    out = {}
    gen = lambda i: np.random.default_rng(6500 + i)
    first = {"east15": m.seen_or_fewer(0, 120, 15, 20), "west9": m.seen_or_fewer(2, 120, 9, 60),
             "accept": m.accept_probs(tol, sp, sm, tol)[1], "same3": lw.both_miss(3., lw.RHO),
             "allleft": m.survivors_closed(0, lw.SX, lw.A50, S), "k6": .95, "k1645": m.rate_limit_above_truth(z, 6)}

    def put(key, x):
        p = float(x.mean())
        se = sqrt(p * (1 - p) / n)
        out[key] = dict(diff=first[key] - p, n=n, se=se, z=(first[key] - p) / se)

    for i, (key, M, take, k) in enumerate((("east15", 15, 20, 0), ("west9", 9, 60, 2))):
        g, bad, seen = gen(i), np.full(n, M), np.zeros(n, int)
        for t in range(take):                            # one piece after the other, not put back
            hit = g.random(n) * (120 - t) < bad
            bad -= hit
            seen += hit
        put(key, seen <= k)
    g = gen(2)
    x = g.normal(0, sp, n)
    put("accept", (abs(x) > tol) & (abs(x + g.normal(0, sm, n)) <= tol))
    g, pc = gen(3), c.WP["p_catch_at_hold"]
    u = 30 - g.integers(1, 31, n) + 1 + 30 * (g.geometric(pc, n) - 1)
    se = float(u.std() / sqrt(n))
    d = m.units_at_risk(30, pc) - float(u.mean())
    out["risk"] = dict(diff=d, n=n, se=se, z=d / se)
    g = gen(4)
    y = log(3.) + g.normal(0, sh, n)
    put("same3", (y + g.normal(0, se1, n) < log(lw.A50)) & (y + g.normal(0, se1, n) < log(lw.A50)))
    g = gen(5)
    put("allleft", g.normal(0, lw.SX, n) + g.normal(0, S, n) < log(lw.A50))
    x = gen(6).standard_normal((n, 6))
    xb, s = x.mean(1), x.std(1, ddof=1)
    put("k6", xb - k6 * s <= -z)
    put("k1645", xb - z * s > -z)
    return out


def main():
    r = Report()
    r.line(f"difference = first route minus second; seed {SEED}")
    for x in rows:
        r.line(f"{x['key']:8s} {x['diff']:+.2e}" + (f"  z = {x['z']:+.2f}, n = {x['n']}, se = {x['se']:.1e}" if x["z"] is not None else "") + f"  {x['indep']}")
    r.line("every sampled row again, 4000000 draws, seeds 6500 to 6506 (k6 and k1645 share one set)")
    for key, x in again().items():
        r.line(f"{key:8s} {x['diff']:+.2e}  z = {x['z']:+.2f}, se = {x['se']:.1e}")
        next(y for y in rows if y["key"] == key)["again"] = x
    from math import erf
    big = max(abs(x["z"]) for x in rows if x["z"] is not None)
    r.kv("largest difference of the first eight, chance of one so large", f"{big:.2f}, {1 - erf(big / sqrt(2)) ** 8:.2f}")
    r.line("factor k, 95/95, for 10, 30, 100 results: " + ", ".join(f"{m.k_unknown_sigma(.05, .95, i):.3f}" for i in (10, 30, 100)))
    r.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch64", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(rows, fh, indent=1)


if __name__ == "__main__":
    main()
