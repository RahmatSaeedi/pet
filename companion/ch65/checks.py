r"""Chapter 65 checks: one quantity, two routes.  Simulated rows carry seed, number and standard error of the
simulated mean.  A row that would only call the same formula twice is not here.  The model and its inputs are
the same on both sides of every row.  Raw strings only."""
import itertools
import json
import math
import os
import random

import common as c
import l_play
import l_vial as lp
import model as m
from common import Rep as Report
from homayoun.report import ROOT
from l_byhand import small_tasks
from l_daybyday import walk

SEED, BIG = c.MC["seed"], c.MC["n_big"]
rows, V = [], {}


def add(key, a, b, n=0, se=0.0):
    rows.append({"key": key, "a": float(a), "b": float(b), "n": int(n), "se": float(se)})


def sim(f, n):
    rng = random.Random(SEED)
    s = s2 = 0.0
    for _ in range(n):
        x = f(rng)
        s, s2 = s + x, s2 + x * x
    mu = s / n
    return mu, math.sqrt((s2 / n - mu * mu) / (n - 1))


# puzzle
h, cnt, first = l_play.histories(BIG, SEED)                    # attempt after attempt; never calls lp.days
b = lp.base()
for k in ("now", "all", "after"):
    add("days_" + k, b[k], h[k][0], BIG, h[k][1])
add("after_now", 1 - (1 - lp.P) ** len(lp.AFTER), cnt["after<now"], BIG, math.sqrt(cnt["after<now"] * (1 - cnt["after<now"]) / BIG))
p1 = (1 - lp.P) ** lp.N
add("first", p1, first, BIG, math.sqrt(p1 * (1 - p1) / BIG))
R = [lp.RA if s == "after" else lp.RB for s in lp.SIDE]
add("sets", b["after"], min(lp.days(set(q), [lp.P] * lp.N, R, [lp.T] * lp.N) for z in range(lp.N + 1) for q in itertools.combinations(range(lp.N), z)))
# longest chain of the network by recursion
tasks = c.system_tasks()
pred, dur = {t[0]: t[2] for t in tasks}, {t[0]: t[1] for t in tasks}


def longest(n):
    return dur[n] + max((longest(x) for x in pred[n]), default=0.0)


add("cpm", m.cpm(tasks)[1], max(longest(n) for n in pred))
# two crews, seven tests: the rule against every priority list
T = small_tasks()
res, L, _ = m.cpm(T)
nm = [t[0] for t in T]
tail = {k: L - res[k]["LS"] for k in nm}
best = min(m.list_schedule(T, 2, priority={k: 7 - i for i, k in enumerate(p)})[0] for p in itertools.permutations(nm))
add("lists", m.list_schedule(T, 2, priority=tail)[0], best)
# the scheduler against one that walks through the calendar and never looks ahead
crew = {t[0] for t in tasks if t[0].startswith("test_") or t[0] == "itest"}
add("walk7", m.list_schedule(T, 2)[0], walk(T, 2, m.chain_lengths(T), set(nm))[0])
add("walk12", m.list_schedule(tasks, 1, crew_names=crew)[0], walk(tasks, 1, m.chain_lengths(tasks), crew)[0])
# repeated test
q, d, rf = c.RT["q_fail"]["HV"], c.NW["test_days"]["HV"], c.RT["rework_fraction"]
mu, se = sim(lambda g: m.sample_duration(g, d, q, rf, 10 ** 9), BIG)
add("retest", m.expected_duration(d, q, rf), mu, BIG, se)
E = m.expected_duration(d, q, rf)
var, sev = sim(lambda g: (m.sample_duration(g, d, q, rf, 10 ** 9) - E) ** 2, BIG)
sd = math.sqrt(m.var_duration(d, q, rf))
add("retestsd", sd, math.sqrt(var), BIG, sev / (2 * sd))
# order of tests
rate, du = c.VA["change_rate_per_week"], c.VA["duration_days"]
add("order", m.expected_invalid(m.smith_order(list(rate), rate, du), rate, du), m.best_order_bruteforce(list(rate), rate, du)[1])
# requirements: four items that stand alone, against the 64 states
e = c.EV["items"]
P4 = math.prod(1 - e[v[0]] for v in c.EV["covers"].values() if len(v) == 1)
add("evid", P4, __import__("l_cover").p_all_verified_exact(c.EV["covers"], e))
# run of three good batches
add("run", m.expected_batches_to_run(0.1, 3), m.expected_batches_markov(0.1, 3))
# list of open items: continuous time against weeks
lam, tau, cap = c.FL["lambda0_per_week"], c.FL["tau_weeks"], c.FL["capacity_per_week"]
N, bl = 0.0, []
for k in range(1, 61):
    N = max(0.0, N + m.flow_arrivals_expected(lam, tau, k) - cap)
    bl.append(N)
add("peak", m.peak_backlog(lam, tau, cap), max(bl))
# judges with a common error
pn = c.PN
pe, se = m.panel_mc(70, 75, 5, pn["sigma_rater"], pn["sigma_bias"], pn["mc_n"], SEED, pn["sigma_shared"], pn["shared_mean"])
add("panel", m.p_panel_passes(70, 75, 5, pn["sigma_rater"], pn["sigma_bias"], pn["sigma_shared"], pn["shared_mean"]), pe, pn["mc_n"], se)
# a round that only looks
LK, lt = c.A("look"), c.DC["loss_ratio_per_week"] * c.DC["cycle_weeks"]


def hist(g):
    if g.random() < LK["p_ready"]:
        return lt
    return lt + (LK["repair_loss"] if g.random() < LK["sensitivity"] else 1.0)


mu, se = sim(hist, BIG)
add("look", lt + (1 - LK["p_ready"]) * (1 - LK["sensitivity"] * (1 - LK["repair_loss"])), mu, BIG, se)

# forecast.mean_error_weeks (hand-over key): fitted model against simulated projects
rng = random.Random(SEED)
K, nsim = c.SE["observed_weeks"], c.MC["n"] // 10
err = []
for _ in range(nsim):
    a = [m.poisson_draw(rng, m.flow_arrivals_expected(lam, tau, k)) for k in range(1, 61)]
    th, Dh = m.fit_poisson_rate(a[:K])
    err.append(m.tail_clear_week(a[:K], cap, Dh, th) - m.realised_clear_week(a, cap))
V["fcst"] = sum(err) / nsim

if __name__ == "__main__":
    r = Report()
    for x in rows:
        z = f"{(x['a'] - x['b']) / x['se']:+.2f} se (n {x['n']}, se {x['se']:.2e})" if x["n"] else f"{x['a'] - x['b']:+.2e}"
        r.line(f"{x['key']:10s} {x['a']:.5f} {x['b']:.5f}  {z}")
    r.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch65", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"rows": rows, "values": V}, fh, indent=1)
