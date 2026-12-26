r"""Lessons c-path and c-float: the critical path of a procurement package, its float, and what a
late activity does to the project (A-1220).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch62/l_chain.py"""
import math
import random

import common as c
import model as m
from homayoun.report import Report

TASKS = c.TASKS

MAIN = __name__ == "__main__"
# ------------------------------------------------------------------ c-path
r = Report()
r.line("Critical path method for the package of A-1220 (days)")
# [start: cpm]
res, length, order = m.cpm(TASKS)
crit = m.critical_names(res)
# [end: cpm]
r.table(["activity", "d", "ES", "EF", "LS", "LF", "TF", "FF"],
        [[n, res[n]["d"], res[n]["ES"], res[n]["EF"], res[n]["LS"], res[n]["LF"],
          res[n]["TF"], res[n]["FF"]] for n in order],
        ["", ".0f", ".0f", ".0f", ".0f", ".0f", ".0f", ".0f"])
r.line()
r.kv("project length", length, ".0f", "d")
r.kv("number of activities", len(TASKS))
r.kv("critical activities", len(crit))
r.kv("sum of their durations", sum(res[n]["d"] for n in crit), ".0f", "d")
r.line("critical path:")
r.line("  " + " > ".join(crit[:6]))
r.line("  " + " > ".join(crit[6:]))
r.line()
# a path-by-path view of the four routes into the install activity
r.line("The four routes into install: length of the chain that ends at each")
for n in ("receive", "foundation", "embeds", "b_receive"):
    r.kv(f"  route ending at {n}", res[n]["EF"], ".0f", "d")
if MAIN:
    r.save(c.out("l_path"))

# ------------------------------------------------------------------ c-float
r = Report()
r.line("What a late activity does to the project (A-1220)")
cost = c.CH["delay_cost_cu_per_day"]
# [start: delay]
def slip(name, delta):
    return m.project_length_with(TASKS, name, delta) - length
# [end: delay]
rows = []
for name, delta in (("manufacture", 40), ("excavate", 100), ("excavate", 227),
                    ("excavate", 300), ("embeds", 200), ("b_make", 8), ("b_make", 25),
                    ("vdesign", 25), ("tender", 15)):
    s = slip(name, delta)
    rows.append([name, delta, res[name]["TF"], s, max(0.0, delta - res[name]["TF"]), s * cost])
r.table(["activity", "late by d", "TF d", "slip d", "max(0,late-TF)", "cost cu"], rows,
        ["", ".0f", ".0f", ".0f", ".0f", ".2f"])
r.line()
r.line("Float is shared along a chain: late by 150 d in excavate, then foundation")
r.kv("  slip of excavate alone 150 d", slip("excavate", 150), ".0f", "d")
t2 = [(n, d + (150 if n == "excavate" else 0) + (100 if n == "foundation" else 0), p)
      for n, d, p in TASKS]
r.kv("  both: excavate 150 d and foundation 100 d", m.cpm(t2)[1] - length, ".0f", "d")
r.kv("  sum of the two delays", 250.0, ".0f", "d")
r.kv("  total float of excavate", res["excavate"]["TF"], ".0f", "d")
r.kv("  total float of foundation", res["foundation"]["TF"], ".0f", "d")
r.kv("  free float of excavate", res["excavate"]["FF"], ".0f", "d")
r.kv("  free float of foundation", res["foundation"]["FF"], ".0f", "d")
r.line()
r.line("Near-critical second package (b_*): float 10 d, shared by four activities")
t3 = [(n, d + (6 if n in ("b_design", "b_make") else 0), p) for n, d, p in TASKS]
r.kv("  b_design +6 d and b_make +6 d together", m.cpm(t3)[1] - length, ".0f", "d")
r.kv("  each alone", m.cpm([(n, d + (6 if n == "b_make" else 0), p)
                           for n, d, p in TASKS])[1] - length, ".0f", "d")
r.line()

# ---------- Monte Carlo of durations: the project is longer than the critical path says
s_ln = c.CH["dur_logsd"]
n_mc = int(c.CH["mc_n"])
rnd = random.Random(int(c.CH["mc_seed"]))
names = [t[0] for t in TASKS]
# [start: mc]
crit_hits = {n: 0 for n in names}
lens = []
for _ in range(n_mc):
    t = [(n, d * math.exp(s_ln * rnd.gauss(0.0, 1.0)), p) for n, d, p in TASKS]
    rr, L, _o = m.cpm(t)
    lens.append(L)
    for n in m.critical_names(rr, tol=1e-6):
        crit_hits[n] += 1
# [end: mc]
mean_L = sum(lens) / n_mc
sd_L = math.sqrt(sum((x - mean_L) ** 2 for x in lens) / (n_mc - 1))
main_mean = sum(res[n]["d"] for n in crit if n != "install") * math.exp(0.5 * s_ln ** 2)
main_mean += res["install"]["d"] * math.exp(0.5 * s_ln ** 2)
r.line(f"Monte Carlo: every duration lognormal, median = planned, log-sd {s_ln}")
r.kv("histories n", n_mc)
r.kv("planned critical path length", length, ".0f", "d")
r.kv("mean of the main chain alone (sum d e^(s^2/2))", main_mean, ".1f", "d")
r.kv("mean project length", mean_L, ".1f", "d")
r.kv("standard error of that mean", sd_L / math.sqrt(n_mc), ".2f", "d")
r.kv("sd of project length", sd_L, ".1f", "d")
r.kv("merge effect: mean length minus the main chain mean", mean_L - main_mean, ".1f", "d")
lens.sort()
p_plan = sum(1 for x in lens if x <= length) / n_mc
r.kv("share of histories no longer than the plan", p_plan, ".4f")
r.kv("standard error of that share", math.sqrt(p_plan * (1 - p_plan) / n_mc), ".4f")
r.line()
r.line("Probability that an activity is on the critical path (se = sqrt(p(1-p)/n)):")
rows = []
for n in names:
    p = crit_hits[n] / n_mc
    rows.append([n, p, math.sqrt(p * (1 - p) / n_mc)])
r.table(["activity", "P(critical)", "se"], rows, ["", ".4f", ".4f"])
if MAIN:
    r.save(c.out("l_float"))
    c.publish(chain_length=length, chain_mc_mean=mean_L, chain_mc_se=sd_L / math.sqrt(n_mc),
              chain_main_mean=main_mean, chain_mc_n=n_mc, chain_p_plan=p_plan)
