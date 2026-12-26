r"""Chapter 66, the puzzle: three parts of the cyclotron line, ten ages at failure each (A-1318), all with a mean of
120 working days, so together one failure per 40 working days (Chapter 5, A-093).  What does renewal every quarter do?
Count from the list, then the same question for life distributions, then every input and the form varied.
Raw strings only."""
import math

import numpy as np
from scipy import optimize, special

import common as c

MAIN = __name__ == "__main__"
P = c.A("puzzle")
AGES = {k: list(P["ages"][k]) for k in ("washer", "card", "valve")}
T0, YD = float(P["renew_d"]), float(P["year_d"])
SHAPE = {"washer": float(P["weibull_k"]["washer"]), "card": 1.0, "valve": float(P["weibull_k"]["valve"])}
MEAN = float(P["mean_d"])


def from_list(ages, T):
    """failures before T, days run (each piece runs min(age, T)), failures per day under renewal at age T."""
    nf = sum(a < T for a in ages)
    run = sum(min(a, T) for a in ages)
    return nf, run, nf / run


# ---------------------------------------------------------------- life distributions with a given mean and cv
def cv_of_k(k):
    return math.sqrt(math.gamma(1 + 2 / k) / math.gamma(1 + 1 / k) ** 2 - 1)


def weib_k(cv):
    return optimize.brentq(lambda k: cv_of_k(k) - cv, 0.2, 60)


def sf(form, mean, cv):
    """survival function R(t) of the named form with this mean and coefficient of variation"""
    if form == "weibull":
        k = weib_k(cv)
        eta = mean / math.gamma(1 + 1 / k)
        return lambda t: np.exp(-(np.asarray(t, float) / eta) ** k)
    if form == "gamma":
        a = 1 / cv ** 2
        return lambda t: special.gammaincc(a, np.asarray(t, float) * a / mean)
    if form == "lognormal":
        s = math.sqrt(math.log(1 + cv ** 2))
        m0 = math.log(mean) - s * s / 2
        return lambda t: special.ndtr(-(np.log(t) - m0) / s)
    if form == "invgauss":
        lam = mean / cv ** 2

        def q(t):
            t = np.asarray(t, float)
            w = np.sqrt(lam / t)
            return special.ndtr(-w * (t / mean - 1)) - np.exp(2 * lam / mean + special.log_ndtr(-w * (t / mean + 1)))
        return q
    raise ValueError(form)


FORMS = ("weibull", "gamma", "lognormal", "invgauss")
GX, GW = np.polynomial.legendre.leggauss(200)
GU = 0.5 * (GX + 1)


def rate(form, mean, cv, T):
    """long-run failures per day with renewal at age T: F(T) / int_0^T R; t = T u^3 resolves a steep start."""
    R = sf(form, mean, cv)
    ir = float(np.sum(0.5 * GW * R(T * GU ** 3) * 3 * T * GU ** 2))
    return (1.0 - float(R(T))) / ir


CV = {n: cv_of_k(SHAPE[n]) for n in SHAPE}


def firm(width, n, rng, what=("mean", "cv", "T", "form")):
    keys = ["washer_better", "all_worse_than_washer", "all_worse_than_none", "valve_worse", "card_within_10",
            "washer_gain_half"]
    cnt = dict.fromkeys(keys, 0)
    for _ in range(n):
        f = lambda on: 1 + (width * (2 * rng.random() - 1) if on in what else 0.0)
        T = T0 * f("T")
        r0, r1 = {}, {}
        for nm in SHAPE:
            form = FORMS[int(rng.integers(4))] if "form" in what else "weibull"
            mu = MEAN * f("mean")
            r0[nm], r1[nm] = 1 / mu, rate(form, mu, CV[nm] * f("cv"), T)
        none = sum(r0.values())
        wash = r1["washer"] + r0["card"] + r0["valve"]
        alle = sum(r1.values())
        cnt["washer_better"] += wash < none
        cnt["all_worse_than_washer"] += alle > wash
        cnt["all_worse_than_none"] += alle > none
        cnt["valve_worse"] += r1["valve"] > r0["valve"]
        cnt["card_within_10"] += abs(r1["card"] / r0["card"] - 1) < 0.10
        cnt["washer_gain_half"] += r1["washer"] < 0.5 * r0["washer"]
    return {k: v / n for k, v in cnt.items()}


def year_counts(policy, n, rng):
    """failures of the three parts in one year of YD days, started from a random long-run state (burn-in 3 years)."""
    tot = np.zeros(n)
    for nm in SHAPE:
        k = SHAPE[nm]
        eta = MEAN / math.gamma(1 + 1 / k)
        ren = policy[nm]
        t = np.zeros(n)
        alive = np.ones(n, bool)
        end = 4 * YD
        while alive.any():
            life = eta * rng.weibull(k, n)
            T = ren if ren else np.inf
            step = np.minimum(life, T)
            tn = t + step
            tot += alive & (life < T) & (tn > 3 * YD) & (tn <= end)
            t = np.where(alive, tn, t)
            alive = t < end
    return tot


r = c.Rep()


r.line("The puzzle (A-1318): ten ages at failure of three parts, working days")
for nm, a in AGES.items():
    r.line(f"{nm:7s} " + " ".join(f"{x:4d}" for x in a) + f"   sum {sum(a)}")
LIST = {}
r.line("")
r.line("Counted from the list: renewal at 60 d")
for nm, a in AGES.items():
    nf, run, q = from_list(a, T0)
    LIST[nm] = (nf, run, YD * q, YD * len(a) / sum(a))
    r.line(f"{nm:7s} failed before 60 d: {nf}   days run: {run}   per year: {YD * q:.2f}   without renewal {YD * len(a) / sum(a):.2f}")
none = sum(v[3] for v in LIST.values())
wash = LIST["washer"][2] + LIST["card"][3] + LIST["valve"][3]
alle = sum(v[2] for v in LIST.values())
r.kv("failures per year, no renewal", none, ".2f")
r.kv("failures per year, washer only", wash, ".2f")
r.kv("failures per year, all three", alle, ".2f")
r.line("")
r.line("Same question for Weibull lives with the same mean")
W = {}
for nm in SHAPE:
    W[nm] = (YD * rate("weibull", MEAN, CV[nm], T0), YD / MEAN)
    r.line(f"{nm:7s} k {SHAPE[nm]:.1f} cv {CV[nm]:.3f}  per year, renewed {W[nm][0]:.3f}  not renewed {W[nm][1]:.3f}  F(60) {1 - float(sf('weibull', MEAN, CV[nm])(T0)):.4f}")
r.kv("no renewal", sum(v[1] for v in W.values()), ".2f")
r.kv("washer only", W["washer"][0] + W["card"][1] + W["valve"][1], ".2f")
r.kv("all three", sum(v[0] for v in W.values()), ".2f")
FIRM = {}
if MAIN:
    r.line("")
    r.line("Forms at equal mean and cv: failures per year of one part, renewed at 60 d (not renewed 2.083)")
    for nm in SHAPE:
        r.line(f"{nm:7s} " + "  ".join(f"{fo} {YD * rate(fo, MEAN, CV[nm], T0):.3f}" for fo in FORMS))
    rng = np.random.default_rng(int(P["mc_seed"]))
    r.line("")
    r.line("Share of 2000 varied cases in which a statement holds")
    for tag, what in (("all inputs and form", ("mean", "cv", "T", "form")), ("mean only", ("mean",)), ("spread only", ("cv",)),
                      ("renewal age only", ("T",))):
        for w in (0.10, 0.25, 0.50):
            q = firm(w, 2000, rng, what)
            FIRM[(tag, w)] = q
            r.line(f"{tag:20s} +-{100 * w:.0f} %  " + "  ".join(f"{k} {v:.3f}" for k, v in q.items()))
    q = firm(0.0, 2000, rng, ("form",))
    r.line("form only  " + "  ".join(f"{k} {v:.3f}" for k, v in q.items()))
    r.line("")
    N = 100000
    pol = {"none": dict(washer=None, card=None, valve=None), "washer": dict(washer=T0, card=None, valve=None),
           "all": dict(washer=T0, card=T0, valve=T0)}
    Y = {k: year_counts(v, N, rng) for k, v in pol.items()}
    for k, v in Y.items():
        r.line(f"one year, {k:7s} mean {v.mean():.3f}  sd {v.std():.2f}  se {v.std() / math.sqrt(N):.4f}")
    r.kv("P(year with all has more failures than year with washer only)", float((Y['all'] > Y['washer']).mean()), ".3f")
    r.kv("P(fewer)", float((Y['all'] < Y['washer']).mean()), ".3f")
    r.kv("P(year with all has more failures than year with none)", float((Y['all'] > Y['none']).mean()), ".3f")
    r.kv("P(fewer)", float((Y['all'] < Y['none']).mean()), ".3f")
    r.kv("P(washer year fewer than none year)", float((Y['washer'] < Y['none']).mean()), ".3f")
    r.save(c.out("l_quarter"))
