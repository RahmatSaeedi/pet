r"""Chapter 66: under which conditions do the results of the lessons stand?  Monitoring when the spare part is on its way;
the wait for a part when the line stands still; the border of the cost ratio; what a list says about the law behind it;
how often to look for a sign; the purchases of the greedy method.  Every plan has its own random draws.  Raw strings only."""
import math

import numpy as np
from scipy import stats

import common as c
import l_best as lb
import l_quarter as lp
import l_warn as lw
import model as m

MAIN = __name__ == "__main__"
SEED = 6620
r = c.Rep()
L = float(c.LG["lead_d"])


# ---------------------------------------------------------------- border of the cost ratio
def border(nf, d, n, mean):
    """cost ratio at which renewal and waiting cost the same: (n - nf + c nf)/d = c/mean"""
    return ((n - nf) / d) / (1 / mean - nf / d)


r.line("Cost ratio above which renewing the washer beats waiting, from the list and from a Weibull life")
CSTAR = {}
for T in (60, 78, 90, 94):
    nf, d, _ = lp.from_list(lp.AGES["washer"], T)
    R = lp.sf("weibull", lp.MEAN, lp.CV["washer"])
    q = float(R(T))
    ir = (1 - q) / lp.rate("weibull", lp.MEAN, lp.CV["washer"], T)
    CSTAR[T] = (border(nf, d, 10, lp.MEAN), (q / ir) / (1 / lp.MEAN - (1 - q) / ir))
    r.line(f"  age {T}: list {CSTAR[T][0]:.2f}   Weibull {CSTAR[T][1]:.2f}   mean life / age {lp.MEAN / T:.2f}")
if MAIN:
    rng = np.random.default_rng(SEED)
    for w in (0.10, 0.25, 0.50):
        got = []
        for _ in range(4000):
            f = lambda: 1 + w * (2 * rng.random() - 1)
            fo, mu, cv, T = lp.FORMS[int(rng.integers(4))], lp.MEAN * f(), lp.CV["washer"] * f(), 60 * f()
            q = float(lp.sf(fo, mu, cv)(T))
            ra = lp.rate(fo, mu, cv, T)
            ir = (1 - q) / ra if q < 1 else T
            den = 1 / mu - (1 - q) / ir
            got.append((q / ir) / den if den > 0 else np.inf)
        p = np.percentile(got, [5, 50, 95])
        r.line(f"  +-{100 * w:.0f} %, 4000 cases, seed {SEED}: 5 % {p[0]:.2f}  50 % {p[1]:.2f}  95 % {p[2]:.2f}")

r.line("")
r.line("The part of the lesson (k 2.5, 10000 h): cost relative to waiting")
E, K = c.BATH["weibull_eta_h"], c.BATH["weibull_k"]
T8 = m.age_opt(E, K, 8.0)[0]
r.line(f"  ratio 8, age 1000 h: {m.age_cost_rate(1000.0, E, K, 8.0) / m.run_to_failure_rate(E, K, 8.0):.3f}")
r.line(f"  ratio 2, age {T8:.0f} h: {m.age_cost_rate(T8, E, K, 2.0) / m.run_to_failure_rate(E, K, 2.0):.3f}")
T2, C2 = m.age_opt(E, K, 2.0)
r.line(f"  ratio 2, best age {T2:.0f} h: {C2 / m.run_to_failure_rate(E, K, 2.0):.3f}")

# ---------------------------------------------------------------- the valve form behind "worse than none"
r.line("")
r.line("All three worse than no programme, by the form of the valve life, inputs +-10 %, 1000 cases each form")
if MAIN:
    rng = np.random.default_rng(SEED + 1)
    for fv in lp.FORMS:
        k = 0
        for _ in range(1000):
            f = lambda: 1 + 0.1 * (2 * rng.random() - 1)
            T, r0, r1 = 60 * f(), 0.0, 0.0
            for nm in lp.SHAPE:
                fo = fv if nm == "valve" else lp.FORMS[int(rng.integers(4))]
                mu = lp.MEAN * f()
                r0 += 1 / mu
                r1 += lp.rate(fo, mu, lp.CV[nm] * f(), T)
            k += r1 > r0
        r.line(f"  {fv:10s} {k / 1000:.3f}")
    rng = np.random.default_rng(SEED + 2)
    n, w1, w2 = 40000, 0, 0
    ra = {}
    for nm in lp.SHAPE:
        a = lp.MEAN / math.gamma(1 + 1 / lp.SHAPE[nm]) * rng.weibull(lp.SHAPE[nm], (n, 10))
        ra[nm] = ((a < 60).sum(1) / np.minimum(a, 60).sum(1), 10 / a.sum(1))
    al = sum(v[0] for v in ra.values())
    r.line(f"  {n} fresh sets of ten ages: all worse than washer only {(al > ra['washer'][0] + ra['card'][1] + ra['valve'][1]).mean():.3f}, all worse than none {(al > sum(v[1] for v in ra.values())).mean():.3f}")

# ---------------------------------------------------------------- from the list to the law
r.line("")
r.line("If the rate were constant with mean 120 d")
p78 = math.exp(-78 / 120)
r.line(f"  one piece passes 78 d: {p78:.3f}; all ten: {p78 ** 10:.5f}")
p60 = 1 - math.exp(-0.5)
r.line(f"  six or more of ten fail before 60 d: {stats.binom.sf(5, 10, p60):.3f}")
if MAIN:
    rng = np.random.default_rng(SEED + 3)
    a = 120 * rng.exponential(size=(400000, 10))
    q = ((a < 60).sum(1) / np.minimum(a, 60).sum(1)) / (10 / a.sum(1))
    qv = (6 / 316) / (10 / 1200)
    r.line(f"  a list with a ratio of {qv:.2f} or more: {(q >= qv).mean():.4f}  (400000 lists, seed {SEED + 3})")
v = lp.AGES["valve"]
r.line(f"  valve after 60 d: {sum(x > 60 for x in v)} failures in {sum(max(0, x - 60) for x in v)} d, {sum(x > 60 for x in v) / sum(max(0, x - 60) for x in v):.4f} per d")

# ---------------------------------------------------------------- monitoring, spare on the shelf or on its way
ROAD = {}
if MAIN:
    r.line("")
    r.line("Bearing: run per bearing when 0.6 % fail in service; 60000 machines per plan, readings every 14 d")
    N = 60000
    LV = tuple(np.arange(1.0, 7.01, 0.25))
    target = 0.006
    for q, (nm, cvd) in enumerate((("same drift", 0.0), ("drift differs", lw.CVD))):
        tf, _ = lw.lives(N, cvd, np.random.default_rng(SEED + 10 + 10 * q), levels=(6.0,))
        T = float(np.quantile(tf, target))
        ROAD[(nm, "age")] = float(np.minimum(tf, T).mean())
        r.line(f"  {nm:14s} fixed age {T:.0f} d: run {ROAD[(nm, 'age')]:.0f} d")
        for j, (what, lag) in enumerate((("shelf", 0.0), ("on its way", L))):
            tf, ta = lw.lives(N, cvd, np.random.default_rng(SEED + 11 + 10 * q + j), levels=LV)
            sh = np.array([(tf < ta[:, i] + lag).mean() if lag else (tf <= ta[:, i]).mean() for i in range(len(LV))])
            run = np.array([np.minimum(tf, ta[:, i] + lag).mean() for i in range(len(LV))])
            a = float(np.interp(target, sh, LV))
            ROAD[(nm, what)] = (a, float(np.interp(a, LV, run)))
            r.line(f"  {nm:14s} alert, spare {what:10s}: level {a:.1f}, run {ROAD[(nm, what)][1]:.0f} d, gain over the fixed age {ROAD[(nm, what)][1] / ROAD[(nm, 'age')]:.2f}")

    rng = np.random.default_rng(SEED + 40)
    s = 0.3 * rng.standard_normal((200000, 14)) + 0.05
    r.line(f"  the index falls on {(s[:, 0] < 0).mean():.2f} of the days and over {(s.sum(1) < 0).mean():.2f} of the fortnights")
    r.line(f"  sd of the difference of two readings a fortnight apart: {math.sqrt(2 * 1.5 ** 2 + 14 * 0.09):.2f}")

    # ------------------------------------------------------------ one line that stands still while it waits
    r.line("")
    r.line("One line, half the failures need a part, 30 d on its way; 400000 failures that need a part, 20 batches")
    for S in (1, 2):
        rng = np.random.default_rng(SEED + 50 + S)
        n = 400000
        up = rng.exponential(40.0, n) + 0.0
        k = rng.geometric(0.5, n) - 1                                  # failures without a part since the last demand
        gap = np.array([0.0] * n)
        gap = up + np.where(k > 0, rng.gamma(np.maximum(k, 1), 40.0) + 0.9 * k, 0.0)
        t, tt, w = 0.0, np.zeros(n), np.zeros(n)
        for i in range(n):
            t += gap[i]
            tt[i] = t
            w[i] = max(0.0, tt[i - S] + L - t) if i >= S else 0.0
            t += w[i] + 0.9
        se = w.reshape(20, -1).mean(1).std(ddof=1) / math.sqrt(20)
        W0 = L - (1 - math.exp(-0.0125 * L)) / 0.0125 if S == 1 else None
        mt = 0.9 + 0.5 * w.mean()
        r.line(f"  {S} spare(s): wait {w.mean():.2f} d (se {se:.3f}), MTTR {mt:.2f} d, A {40 / (40 + mt):.3f}" + (f"; formula {W0:.2f} d" if W0 else ""))

# ---------------------------------------------------------------- how often to look
r.line("")
r.line("Sign visible 45 d before failure, part 30 d on its way: chance that a reading falls in the first 15 d")
for tau in (7, 14, 15, 30, 60):
    r.line(f"  every {tau} d: {min(1.0, 15 / tau):.2f}")
r.line("Rounds of readings: benefit 10 a year when every failure is seen in time, 0.1 per reading (exercise 7)")
TRAP = {}
for tau in (10, 15, 30, 60, 120):
    ben, cost = 10.0 * min(1.0, 15 / tau), 365 / tau * 0.1
    TRAP[tau] = (ben, cost, ben / cost, ben - cost)
    r.line(f"  every {tau:3d} d: benefit {ben:5.2f}  cost {cost:5.2f}  ratio {ben / cost:5.1f}  difference {ben - cost:5.2f}")

# ---------------------------------------------------------------- the greedy method, step by step
import model as _m

a_, b_, *_ = _m.ols_line([0, 5, 10, 15, 20], [2.08, 1.94, 1.78, 1.74, 1.57])
r.line(f"Wall: line through the five printed values: slope {-b_:.4f}, start {a_:.3f}, life {(a_ - 1.2) / -b_:.1f} a")
r.line("")
r.line("Greedy purchases, in order (index of the item, price)")


def trace(b):
    S, left, out = [0] * 7, 2 * b, []
    while True:
        cand = [((m.ebo(S[i], lb.MU[i]) - m.ebo(S[i] + 1, lb.MU[i])) / lb.PR[i], i) for i in range(7) if lb.PR[i] <= left]
        if not cand:
            return S, left / 2, out
        g, i = max(cand)
        if g <= 0:
            return S, left / 2, out
        S[i] += 1
        left -= lb.PR[i]
        out.append((lb.NM[i], left / 2))


TR = {b: trace(b) for b in (100, 150, 200)}
for b, (S, left, o) in TR.items():
    r.line(f"  money {b}: stock {S}, left {left:.0f}, short {lb.tot(S):.4f}")
r.line("  money 200, item bought: money left")
r.line("  " + "; ".join(f"{a} {x:.0f}" for a, x in TR[200][2]))
S, left = [0] * 7, 0
for b in (150, 200):
    ev = [int((2 * b / 7) // p) for p in lb.PR]
    r.line(f"  equal shares of {b}: {ev} spends {sum(e * p for e, p in zip(ev, lb.PR)) / 2:.0f}, short {lb.tot(ev):.4f}")
if MAIN:
    r.save(c.out("l_limits"))
