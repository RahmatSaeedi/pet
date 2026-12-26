r"""Checks of Chapter 61: what the second way does differently, both answers, and whether it is independent.
Raw strings only.  Run from the project root: python -X utf8 companion/ch61/checks.py"""
import json
import math
import os

import numpy as np

import common as c
import lessons as s
import model as m
import puzzle as z

T, G = c.T_F_MIN, c.GAMMA["F-18"]
rows = []
D, W = c.A("late")["delay_min"], [w / 100 for w in c.A("late")["trips_per_100"]]
q = z.BASE
A0 = z.need(q)
rng = np.random.default_rng(61)


def walk(A, slide, dt=0.01):
    """Minute by minute: one vial, decaying in small steps, a dose drawn at every appointment."""
    x, t, k = A, 0.0, 0
    step = 2 ** (-dt / T)
    nxt = q["road"] + q["prep"] + slide
    n_steps = int(round((nxt + 6 * q["gap"]) / dt))
    for i in range(1, n_steps + 1):
        x *= step
        if abs(i * dt - (nxt + k * q["gap"])) < dt / 2:
            if x < q["dose"] * (1 - 1e-6):
                return k
            x -= q["dose"]
            k += 1
            if k == q["n"]:
                return k
    return k


# 1 thresholds
th = z.thresholds(q)
lo, hi = 0.0, 120.0
for _ in range(14):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if walk(A0, mid) >= 5 else (lo, mid)
rows.append(("thr", th[1], (lo + hi) / 2, None))
# 2 lost appointments, drawn mornings
N = 400_000
d1, d2 = rng.choice(D, N, p=W), rng.choice(D, N, p=W)
tab = z.table(q, D, [100 * w for w in W])
f = 2 ** (q["margin"] / T)
look = {d: q["n"] - z.served_one(A0 * f, -20.0, d, q)[0] for d in D}
x1 = np.array([look[d] for d in d1])
rows.append(("early", tab["early"][0], 100 * x1.mean(), 100 * x1.std() / math.sqrt(N)))
pair = {(a, b): 6 - z.served_two(A0 / 2, a, b, q)[0] for a in D for b in D}
x2 = np.array([pair[a, b] for a, b in zip(d1, d2)])
rows.append(("two", tab["two"][0], 100 * x2.mean(), 100 * x2.std() / math.sqrt(N)))
# 3 lead shell against the flat wall of Chapter 57
sh = c.values("shell")["25"]
rows.append(("lead", sh["far"] / sh["nocoh"], c.values("lessons")["b57"], None))
# 4 lead shell without scatter: transmission from the analogue count is not separate; narrow beam of 33 and 34
rows.append(("coh", sh["narrow"], sh["nocoh"], None))
# 5 driver: steps of one second
k0 = G * 6000 * sh["narrow"] * 0.9 / 1.59 ** 2
st = sum(k0 / 3600 * 2 ** (-(i + 0.5) / 60 / T) for i in range(5400))
rows.append(("driver", m.trip_dose_uGy(G, 6000, sh["narrow"] * 0.9, 1.59, 90, c.LAM_F), st, None))
# 6 four vans
up = (rng.random((N, 4)) < 0.95).sum(1) >= 3
rows.append(("vans", m.binom_at_least(4, 3, 0.95), up.mean(), up.std() / math.sqrt(N)))
# 7 casks: walk through 60 000 days
back = rng.integers(2, 4, (60_000, 6))
out = 6 + 6 + (back[:-2] == 3).sum(1)
rows.append(("casks", 1 - 1 / 2 ** 6, float((out <= 17).mean()), float((out <= 17).std() / math.sqrt(len(out)))))
# 8 false alarms
zz = rng.standard_normal(N)
rows.append(("flag", m.p_false_flag(2.0), float((abs(zz) > 2).mean()), math.sqrt(0.0455 * 0.9545 / N)))

if __name__ == "__main__":
    r = c.Report()
    r.line("Chapter 61 checks: first way, second way, standard error of the second")
    for k, a, b, se in rows:
        r.kv(k, f"{a:.5g}  {b:.5g}  {'' if se is None else format(se, '.2g')}", "", "")
    r.save(c.out("checks"))
    with open(os.path.join(c.HERE, "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({k: [float(a), float(b), se] for k, a, b, se in rows}, fh, indent=1)
