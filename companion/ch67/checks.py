r"""Chapter 67 checks: two routes to the same number, what differs, and one independence label per row.
Labels: re-run (same calculation by other code); same model, exact against sampling or search; theorem against
enumeration.  No row compares with a measurement, and the text says so."""
import itertools
import json
import math
import os

import numpy as np

import common as c
import l_grade as lg
import l_puzzle as z
import l_two as lt
import model as m
from homayoun.report import ROOT

V, rows = {}, []
EX, SV, RE = "sampling", "search", "re-run"
rng = np.random.default_rng(1967)


def add(key, a, b, label, val, se=None, n=None):
    rows.append([key, a, b, label, float(val), se, n])
    V[key] = float(val)


if __name__ == "__main__":
    # 1 no four rooms hold all pairs: argument of the lesson against all 52360 sets
    blocks = [frozenset(itertools.combinations(g, 2)) for g in itertools.combinations(range(7), 4)]
    add("four", "argument", "enumeration", SV, sum(len(a | b | d | e) == 21 for a, b, d, e in itertools.combinations(blocks, 4)))
    # 2 one given pair left out by ten random rooms
    N = 200000
    r = rng.random((N, 10, 7)).argsort(axis=2)[:, :, :4]
    has = ((r == 3).any(2) & (r == 4).any(2)).any(1)
    p = (5 / 7) ** 10
    add("pair", "(5/7)^10", "sampling", EX, p - (1 - has.mean()), math.sqrt(p * (1 - p) / N), N)
    # 3 mean number of pairs that do not meet with 10 per cent absence, plan of seven
    s = 0.9 ** 2
    ex = 21 * (1 - s) ** 2
    X = np.zeros((7, 7), np.int32)
    for i, g in enumerate(z.SEVEN):
        X[i, list(g)] = 1
    Y = X[None] * (rng.random((100000, 7, 7)) < .9)
    iu = np.triu_indices(7, 1)
    u = (np.einsum("nea,neb->nab", Y, Y)[:, iu[0], iu[1]] == 0).sum(1)
    add("absent", "21 (1-0.81)^2", "sampling", EX, ex - u.mean(), u.std() / math.sqrt(100000), 100000)
    # 4 best split of the work: closed form against small steps
    G = c.GR
    e, _, _ = m.allocate(G["w"], G["n"], G["tau"], 1500.0)
    e2 = lg.best_steps(G["w"], G["n"], "exp", G["tau"], 1500.0, 0.05)
    a, b = m.exposure(G["w"], G["n"], G["tau"], e), lg.left_total(G["w"], G["n"], "exp", G["tau"], e2)
    add("split", "closed form", "steps of 0.05", SV, (b - a) / a)
    # 5 best cautious factor: critical share against minimising the cost of misgrades
    def cost(lk):
        u, o = m.misgrade_rates(c.CA["edges"], c.SIG_CAT, math.exp(lk), c.CA["c_lo"], c.CA["c_hi"], 4000)
        return 20 * u + o
    ks = np.linspace(1.6, 2.1, 101)
    kb = math.exp(ks[int(np.argmin([cost(x) for x in ks]))])
    add("factor", "exp(z sigma)", "search", SV, (kb - m.best_k(20, 1, c.SIG_CAT)) / m.best_k(20, 1, c.SIG_CAT))
    # 6 cycles with three orderings
    b3, t3 = lt.exact_cycle_3()
    ps = lt.cycle_share(3, 3, rng, 40000)
    p = b3 / t3
    add("cycle", "12/216", "sampling", EX, p - ps, math.sqrt(p * (1 - p) / 40000), 40000)
    # 7 meeting complete, two kinds of week
    R, N = c.RO, 100000
    ns, nd = [3] * 9 + [5] * 3, [1] * 9 + [2] * 3
    ex = (1 - R["q_low"]) * m.p_org_filled(R["a_avail"], ns, nd) + R["q_low"] * m.p_org_filled(R["a_low"], ns, nd)
    a = np.where(rng.random(N) < R["q_low"], R["a_low"], R["a_avail"])
    ok = np.ones(N, bool)
    for n, k in zip(ns, nd):
        ok &= rng.binomial(n, a) >= k
    add("meeting", "binomial sums", "sampling", EX, ex - ok.mean(), math.sqrt(ex * (1 - ex) / N), N)
    # 8 list of findings: fixed point against single findings followed one by one
    L = c.LE
    x = np.zeros(4000, int)
    tot, bef = [], []
    for t in range(400):
        cl = rng.binomial(x, L["c_close"])
        x = x - cl + rng.binomial(cl, L["r_recur"])
        if t >= 60 and t % 20 == 0:
            bef.append(x.mean())
        x = x + rng.poisson(L["f_new"], 4000)
        if t >= 60 and t % 20 == 0:
            tot.append(x.mean())
    add("findings", "f/(c(1-r))", "sampling", EX, m.backlog_fixed_point(L["f_new"], L["c_close"], L["r_recur"]) - np.mean(tot), np.std(tot, ddof=1) / math.sqrt(len(tot)), 4000)
    add("findings_before", "f/(c(1-r)) - f", "sampling", EX, m.backlog_fixed_point(L["f_new"], L["c_close"], L["r_recur"]) - L["f_new"] - np.mean(bef), np.std(bef, ddof=1) / math.sqrt(len(bef)), 4000)
    # 9 factor per round, Chapter 63
    add("ch63", "1-c(1-r)", "Chapter 63", RE, 1 - L["c_close"] * (1 - L["r_recur"]) - c.ch63_handover("closure.factor_per_round"))
    # 10 mean share of valid entries: closed form against Simpson
    add("valid", "(1-exp(-x))/x", "Simpson", SV, m.mean_effectiveness(.3, 2.0) - m.simpson(lambda t: math.exp(-.3 * t), 0, 2) / 2)
    json.dump({"rows": rows}, open(os.path.join(ROOT, "companion", "ch67", "expected", "checks.json"), "w", encoding="utf-8", newline="\n"), indent=1)
    rep = c.Rep()
    for k, a, b, lab, v, se, n in rows:
        rep.line(f"{k}: {a} - {b} = {v:+.3e}" + (f", {v / se:+.1f} se, n {n}" if se else "") + f" [{lab}]")
    rep.save(c.out("checks"))
