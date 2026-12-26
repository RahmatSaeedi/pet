r"""Chapter 66, the age of renewal: how flat is the minimum, what does a wrong shape cost, what does the form of the life
distribution change, and from which cost ratio does renewal pay?  Weibull case of Chapter 38 (A-747), ratio A-1300.
Raw strings only."""
import math

import numpy as np
from scipy import optimize

import common as c
import l_quarter as lp
import model as m

MAIN = __name__ == "__main__"
ETA, K, CF = c.BATH["weibull_eta_h"], c.BATH["weibull_k"], c.POL["cost_ratio"]
T0, C0 = m.age_opt(ETA, K, CF)
RTF = m.run_to_failure_rate(ETA, K, CF)
MU = m.mttf_weibull(ETA, K)
CV = lp.cv_of_k(K)
GRID = np.geomspace(0.02, 6, 500)


def cost(form, mean, cv, T, cf):
    R = lp.sf(form, mean, cv)
    ir = float(np.sum(0.5 * lp.GW * R(T * lp.GU ** 3) * 3 * T * lp.GU ** 2))
    q = float(R(T))
    return (q + cf * (1 - q)) / ir


def best(form, mean, cv, cf):
    x = min(GRID, key=lambda g: cost(form, mean, cv, g * mean, cf))
    s = optimize.minimize_scalar(lambda g: cost(form, mean, cv, g * mean, cf), bounds=(x * 0.95, x * 1.05), method="bounded")
    val = min(float(s.fun), cf / mean)
    return float(s.x) * mean, val


r = c.Rep()
r.kv("best age", T0, ".0f", "h")
r.kv("cost at the best age, per 1000 h", 1000 * C0, ".4f")
r.kv("cost of running to failure, per 1000 h", 1000 * RTF, ".4f")
r.line("")
r.line("How flat: age relative to the best one, cost relative to the lowest")
FLAT = {}
for f in (0.25, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0):
    FLAT[f] = m.age_cost_rate(f * T0, ETA, K, CF) / C0
    r.line(f"  {f:4.2f} T*  = {f * T0:6.0f} h   cost x {FLAT[f]:.3f}   saving {1 - FLAT[f] * C0 / RTF:+.3f}")
r.line("")
r.line("Wrong shape: age chosen with k 2.5, same mean life, true shape below")
WRONG = {}
for k in (0.7, 1.0, 1.5, 2.0, 2.5, 3.5, 5.0):
    eta = MU / math.gamma(1 + 1 / k)
    rt = m.run_to_failure_rate(eta, k, CF)
    used = m.age_cost_rate(T0, eta, k, CF)
    top, cb = m.age_opt(eta, k, CF)
    cb = min(cb, rt)
    WRONG[k] = (1 - used / rt, 1 - cb / rt, top)
    r.line(f"  true k {k:3.1f}  saving with the age of k 2.5: {1 - used / rt:+.3f}   with its own best age: {1 - cb / rt:+.3f}")
r.line("")
r.line("From which cost ratio does renewal at the best age save at least 5 %, 20 %?")
for k in (1.5, 2.5, 4.0):
    eta = MU / math.gamma(1 + 1 / k)
    f = lambda cf, g: 1 - min(m.age_opt(eta, k, cf, n=400)[1], m.run_to_failure_rate(eta, k, cf)) / m.run_to_failure_rate(eta, k, cf) - g
    r.line(f"  k {k:3.1f}  5 %: {optimize.brentq(f, 1.05, 40, args=(0.05,), xtol=1e-3):.2f}   20 %: {optimize.brentq(f, 1.05, 60, args=(0.20,), xtol=1e-3):.2f}")
r.line("")
r.line("Form of the distribution at equal mean and cv, cost ratio 8")
FORM = {}
for fo in lp.FORMS:
    t, v = best(fo, MU, CV, CF)
    FORM[fo] = (t, 1 - v * MU / CF, 1 - cost(fo, MU, CV, T0, CF) * MU / CF)
    r.line(f"  {fo:10s} best age {t:6.0f} h  saving {FORM[fo][1]:.3f}   saving at 3925 h {FORM[fo][2]:.3f}")
FIRM = {}
if MAIN:
    rng = np.random.default_rng(6612)
    r.line("")
    r.line("Mean, cv, ratio, age and form varied, 1000 cases; the age of the plan is 3925 h x (1 +- w)")
    for w in (0.10, 0.25, 0.50):
        q = np.zeros(4)
        sv = []
        for _ in range(1000):
            f = lambda: 1 + w * (2 * rng.random() - 1)
            fo = lp.FORMS[int(rng.integers(4))]
            mean, cv, cf, T = MU * f(), CV * f(), CF * f(), T0 * f()
            s = 1 - cost(fo, mean, cv, T, cf) * mean / cf
            b = 1 - best(fo, mean, cv, cf)[1] * mean / cf
            sv.append(s)
            q += [s > 0, s > 0.25, s > 0.5, s > 0.8 * b]
        FIRM[w] = list(q / 1000) + [float(np.percentile(sv, 5)), float(np.percentile(sv, 95))]
        r.line(f"+-{100 * w:.0f} %: saves {q[0] / 1000:.3f}; over 25 % {q[1] / 1000:.3f}; over 50 % {q[2] / 1000:.3f}")
        r.line(f"      at least 0.8 of the best saving {q[3] / 1000:.3f}; saving 5-95 %: {FIRM[w][4]:.2f} to {FIRM[w][5]:.2f}")
    r.save(c.out("l_renew"))
