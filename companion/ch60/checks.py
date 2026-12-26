r"""Checks of the Chapter 60 programs.  Each row names what the second route does differently; a row that only
recounts the same quantity is not a check and is not here.  Written to expected/checks.json and checks.txt."""
import json
import math
import os

import numpy as np

import common as c
import fastday as f
import l_extra as x
import model as m
from homayoun.report import ROOT

P0 = c.base_params()
V = {}

if __name__ == "__main__":
    ND, SEED = int(c.DES["n_days"]), int(c.DES["seed"])
    # 1. event list against one pass over the patients (two codes, same random numbers): largest difference of any wait
    big = 0.0
    n1 = n2 = 0
    for R in (4, 5):
        d = f.days(P0, R, 400, SEED)
        for k in range(400):
            s = m.simulate_day(P0, m.draw_day(P0, np.random.default_rng([SEED, k])), R)
            a = np.sort(np.array(s["waits"])); b = np.sort(d["wait"][k][d["came"][k]])
            big = max(big, float(np.abs(a - b).max()))
            n1 += int((a > 1e-9).sum()); n2 += int((b > 1e-9).sum())
    V["two_codes"] = dict(event=n1, onepass=n2, largest_min=big, days=400)
    # 2. the same answer with another set of random numbers
    LD = int(c.PUZ["long_days"])
    s1, s2 = f.summary(P0, 5, LD, SEED), f.summary(P0, 5, LD, SEED + 7)
    V["seed"] = dict(a=s1["n"], b=s2["n"], se=math.hypot(s1["se"], s2["se"]))
    # 3. Little: area under the number of full rooms (event list) against rate x mean stay (one pass), one drawn day each
    A = B = 0.0
    for k in range(400):
        s = m.simulate_day(P0, m.draw_day(P0, np.random.default_rng([SEED, k])), 6)
        A += s["room_min"]
    d = f.days(P0, 6, 400, SEED)
    B = float((d["scan"][d["came"]] - d["start"][d["came"]] + P0["clean"]).sum())
    V["little"] = dict(area=A / 400, stays=B / 400)
    # 4. Erlang C and mean wait: formula against a simulated queue (from l_extra)
    E = json.load(open(os.path.join(ROOT, "companion", "ch60", "expected", "l_extra.json"), encoding="utf-8"))["erlang"]
    q = [r for r in E if r[0] == 6][0]
    V["erlang_c"] = dict(c=q[2], sim=q[3], se=q[4], wait=q[5], wsim=q[6], wse=q[7])
    # 5. Erlang B: recursion against simulation
    a = 2 / 45 * 88
    p, se = m.loss_sim(2 / 45, 88.0, 6, 1000000, np.random.default_rng(SEED))
    V["erlang_b"] = dict(b=m.erlang_b(a, 6), sim=p, se=se)
    # 6. availability: formula against simulated years with the planned windows
    R = c.REL
    rg = np.random.default_rng(int(R["seed"]) + 5)
    up = np.array([m.sim_year(R["failures_per_year"], R["mttr_days"], R["pm_start_day"][0], R["pm_days"], rg, 0.05).mean() for _ in range(8000)])
    V["avail"] = dict(f=m.avail_renewal(R["failures_per_year"], R["mttr_days"], R["pm_per_year"], R["pm_days"]), sim=float(up.mean()), se=float(up.std(ddof=1) / math.sqrt(len(up))))
    # 7. order of activity: geometric sum against the sum over injections
    import l_hot as h
    ratio = 2 ** (22.5 / c.HL_F18_MIN)
    V["vial"] = dict(prog=h.blocks(1)[0][2] / 1000, geo=1.15 * 0.25 * 2 ** (30 / c.HL_F18_MIN) * (ratio ** 18 - 1) / (ratio - 1))
    # 8. people: minutes of tasks against patients per person of Chapter 1 (other invented inputs)
    S = c.STF
    hrs = (17.1 * sum(S["tasks_min_per_patient"].values()) + sum(S["daily_fixed_min"].values())) / 60
    V["staff"] = dict(tasks=hrs / (S["shift_h"] * S["productive_fraction"]), ratio=17.1 / c.PER_TECH)
    with open(os.path.join(ROOT, "companion", "ch60", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(V, fh, ensure_ascii=False, indent=1)
    r = c.Report()
    for k, v in V.items():
        r.line(k)
        for a, b in v.items():
            r.kv("  " + a, float(b), ".6g")
    c.save(r, "checks")
    print(r.text())
