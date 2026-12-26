"""Lesson c-robust: how stable is the ranking of layouts when the invented
weights are wrong by a lognormal factor."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

L = c.R("link_table")
names = L["elements"]
w0 = m.link_weights(L["freq"], L["importance"])
xs, ys = L["slot_x_m"], L["slot_y_m"]
n = len(names)
rng = random.Random(44)
base = m.all_costs(w0, xs, ys)
best0 = min(base)[1]
asb = tuple(L["as_built"])
r = Report()
N = 300
sig = {"low": math.log(1.3), "high": math.log(2.0)}
r.line(f"{N} weight perturbations; each w_ij multiplied by exp(sigma z), z~N(0,1)")
for tag, s in sig.items():
    same = 0
    rho_sum = 0.0
    regret_sum = 0.0
    regret_max = 0.0
    regs = []
    rhos = []
    for _ in range(N):
        w = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                v = w0[i][j] * math.exp(s * rng.gauss(0, 1))
                w[i][j] = w[j][i] = v
        cs = m.all_costs(w, xs, ys)
        bst = min(cs)
        if bst[1] == best0 or [5 - q for q in bst[1]] == list(best0):
            same += 1
        cost_of_best0 = m.layout_cost(w, xs, ys, best0)
        reg = cost_of_best0 / bst[0] - 1
        regret_sum += reg
        regs.append(reg)
        regret_max = max(regret_max, reg)
        # rank agreement of all 720 costs with base costs
        cb = {p: v for v, p in cs}
        a = [v for v, p in base]
        b = [cb[p] for v, p in base]
        rhos.append(m.spearman(a, b))
    r.line()
    r.kv(f"sigma = {s:.3f} ({tag})", "")
    r.kv("  best layout unchanged (or mirror)", same / N, ".3f")
    r.kv("  mean regret of the base best layout", regret_sum / N, ".4f")
    mu_ = regret_sum / N
    sd_ = (sum((x - mu_) ** 2 for x in regs) / (N - 1)) ** 0.5
    r.kv("  standard error of that mean", sd_ / N ** 0.5, ".4f")
    ps_ = same / N
    r.kv("  standard error of the unchanged share", (ps_ * (1 - ps_) / N) ** 0.5, ".3f")
    r.kv("  share of draws with regret above 5 %", sum(1 for x in regs if x > 0.05) / N, ".3f")
    r.kv("  largest regret", regret_max, ".4f")
    r.kv("  mean Spearman over all arrangements", sum(rhos) / N, ".4f")
    r.kv("  smallest Spearman", min(rhos), ".4f")
    c.publish(**{f"robust_same_{tag}": same / N, f"robust_regret_{tag}": regret_sum / N})
r.save(c.out("l_robust"))
