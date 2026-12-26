r"""Chapter 58 checks: every verification quoted in the chapter, with what DIFFERS between the two
routes.  Writes expected/checks.txt and expected/checks.json (unrounded).  Raw strings only."""
import json
import math
import os
import random

import common as c
import model as m
from homayoun.report import Report, ROOT

lam, V = c.LAM_F, {}
r = Report()
r.line("Chapter 58 checks")
rng = random.Random(5858)

# 1. units placed one by one in a vial against (1-f)^N and the whole chain of the puzzle
f, p, n1 = 0.03, c.INT["p_per_intervention"], c.INT["n_open"]
n, dirty, out = 1000000, 0, 0
for _ in range(n):
    k = sum(rng.random() < p for _ in range(n1))
    if k:
        dirty += 1
        out += not any(rng.random() < f for _ in range(k))
po = m.p_any(n1, p)
exact = 1 - sum(math.comb(n1, k) * p ** k * (1 - p) ** (n1 - k) * (1 - f) ** k for k in range(1, n1 + 1)) - (1 - p) ** n1
left = po - exact
V.update(mc_dirty=1000 * dirty / n, mc_dirty_se=1000 * math.sqrt(po / n), dirty=1000 * po, mc_left=1000 * out / n, mc_left_se=1000 * math.sqrt(left / n), left=1000 * left, mc_n=n)
r.kv("contaminated per 1000: formula", 1000 * po, ".3f")
r.kv("  simulation, se, n", f"{V['mc_dirty']:.3f}, {V['mc_dirty_se']:.3f}, {n}")
r.kv("left after the instant test: formula", 1000 * left, ".3f")
r.kv("  simulation, se", f"{V['mc_left']:.3f}, {V['mc_left_se']:.3f}")

# 2. zero bound: exact against 3/n, and against Chapter 62
V["bound"], V["bound3n"] = 100 * m.zero_failure_bound(100, .05), 3.0
r.kv("100 clean: exact, 3/n", f"{V['bound']:.3f}, 3.000 %")

# 3. one operator: greedy rule against every order
T = c.tasks_dict()
V["greedy"], V["best"] = max(e for _, e in m.list_schedule(T, c.CAPQ).values()), m.best_single_operator(T)[0]
r.kv("one operator: greedy, all orders", f"{V['greedy']:.0f}, {V['best']:.0f} min")

# 4. expected loss of waiting: formula against drawn batches, at p = 0.01
w, s, L, pb = m.wait_cost(lam, 15), c.REL["s_detect"], c.REL["loss_ratio"], 0.01
N, tot, tot2 = 4000000, 0.0, 0.0
for _ in range(N):
    x = w + (L if rng.random() < pb and rng.random() > s else 0.0)
    tot += x
    tot2 += x * x
V["loss_mc"], V["loss_n"] = tot / N, N
V["loss_se"] = math.sqrt((tot2 / N - (tot / N) ** 2) / N)
V["loss"] = w + (1 - s) * pb * L
r.kv("loss of waiting at p 0.01: formula", V["loss"], ".4f")
r.kv("  simulation, se, n", f"{V['loss_mc']:.4f}, {V['loss_se']:.4f}, {N}")

# 5. counts of a decaying sample: closed form against a sum over seconds
a0 = 1.2107e5
sm = sum(0.25 * a0 * math.exp(-lam / 60 * (t + .5)) for t in range(3600))
V["counts"], V["counts_sum"] = m.counts_decaying(0.25, a0, lam / 60, 3600), sm
r.kv("counts in one hour: closed form, sum", f"{V['counts']:.5e}, {sm:.5e}")

# 6. nine batches: queue program against the closed form (module end + dispense + k tests)
D3 = c.A("we_inputs")["day3"]
day = m.batch_day(D3["batches"], D3["modules"], D3["module_min"], D3["turnaround_min"], D3["dispense_min"], V["greedy"], 1)
V["day"], V["day_cf"] = day[-1]["release"], D3["module_min"] + D3["dispense_min"] + D3["batches"] * V["greedy"]
r.kv("nine batches, last release: program, sum", f"{V['day']:.0f}, {V['day_cf']:.0f} min")

# 7. cleaning: closed form against repeated steps
x = 0.0
for _ in range(6):
    x = x * 0.01 + 160.0
V["clean"], V["clean_it"] = m.level_before_clean(20, 8, 2), x
r.kv("surface before a clean: closed form, 6 steps", f"{V['clean']:.4f}, {x:.4f}")
r.save(c.out("checks"))
with open(os.path.join(ROOT, "companion", "ch58", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
    json.dump({"values": V}, fh, indent=1)
