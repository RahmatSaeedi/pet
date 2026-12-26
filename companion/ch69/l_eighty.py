r"""Chapter 69 opening: ten budgets that each suffice at 80 % and ten dates that are each kept at 80 %.

What is computed: P(the total money suffices) and P(all ten dates are kept) against the correlation of the
one common factor; the pencil version with two items; and what happens to both answers when the inputs, the
shape of the items, their sizes and the kind of common cause change.  Two roads: an integral over the common
factor (dates, exact) and simulated histories with fixed seeds (money and dates).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch69/l_eighty.py"""
import math

import numpy as np
from scipy import stats

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
P = c.WI["puzzle"]
K, SG, PB, N, SEED = P["items"], P["log_sd"], P["p_each"], P["mc_n"], P["seed"]


# [start: puzzle]
def histories(rng, n, k, rho):
    """n histories of k standard normal numbers that share one common factor with weight sqrt(rho)."""
    common = rng.standard_normal((n, 1))
    own = rng.standard_normal((n, k))
    return math.sqrt(rho) * common + math.sqrt(1.0 - rho) * own


def both(z, med, sd, p):
    """The two answers for lognormal items: total money suffices, all dates kept."""
    med, sd = np.asarray(med, float), np.asarray(sd, float)
    budget = med * np.exp(sd * m.Phiinv(p))      # each budget suffices with probability p
    x = med * np.exp(sd * z)
    money = x.sum(axis=1) <= budget.sum() * (1 + 1e-12)
    dates = (x <= budget * (1 + 1e-12)).all(axis=1)
    return money.mean(), dates.mean()
# [end: puzzle]


def all_kept(p, k, rho):
    """Exact chance that all k dates are kept, one normal common factor (integral over that factor)."""
    if rho >= 1.0:
        return p
    g = np.linspace(-8.5, 8.5, 6801)          # the common factor; trapezoid rule
    f = stats.norm.cdf((m.Phiinv(p) - math.sqrt(rho) * g) / math.sqrt(1.0 - rho)) ** k * stats.norm.pdf(g)
    return float(np.sum((f[1:] + f[:-1]) * 0.5) * (g[1] - g[0]))


def se(p, n):
    return math.sqrt(max(p * (1 - p), 1e-12) / n)


def base(rho, n=N, seed=SEED, k=K, sd=SG, p=PB):
    z = histories(np.random.default_rng(seed), n, k, rho)
    return both(z, [1.0] * k, [sd] * k, p)


FORMS = {
    "lognormal": lambda u, s: np.exp(s * stats.norm.ppf(u)),
    "gamma": lambda u, s: stats.gamma.ppf(u, 1 / s ** 2) * s ** 2,
    "Weibull": lambda u, s: stats.weibull_min.ppf(u, weib_k(s)),
    "normal": lambda u, s: 1 + s * stats.norm.ppf(u),
    "triangular": lambda u, s: stats.triang.ppf(u, 0.2, loc=1 - 1.0 * s, scale=5.0 * s),
}


def weib_k(s):
    lo, hi = 0.3, 60.0
    for _ in range(80):
        k = math.sqrt(lo * hi)
        cv2 = math.gamma(1 + 2 / k) / math.gamma(1 + 1 / k) ** 2 - 1
        lo, hi = (k, hi) if cv2 > s * s else (lo, k)
    return math.sqrt(lo * hi)


def form_money(name, rho, n=100000, seed=SEED + 1, k=K, sd=SG, p=PB):
    z = histories(np.random.default_rng(seed), n, k, rho)
    x = FORMS[name](stats.norm.cdf(z), sd)
    b = FORMS[name](np.array([p]), sd)[0]
    return float((x.sum(axis=1) <= k * b).mean())


def turning(rho, sd=SG, k=K, n=200000):
    """Budget level p at which the total is exactly as safe as each item."""
    z = histories(np.random.default_rng(SEED + 2), n, k, rho)
    s = np.sort(np.exp(sd * z).sum(axis=1))
    lo, hi = 0.5, 0.95
    for _ in range(40):
        p = (lo + hi) / 2
        f = np.searchsorted(s, k * math.exp(sd * m.Phiinv(p)), side="right") / n
        lo, hi = (p, hi) if f < p else (lo, p)
    return (lo + hi) / 2


def turning_sd(rho, p=PB, k=K, n=200000):
    z = histories(np.random.default_rng(SEED + 3), n, k, rho)
    lo, hi = 0.2, 4.0
    for _ in range(30):
        sd = (lo + hi) / 2
        f = (np.exp(sd * z).sum(axis=1) <= k * math.exp(sd * m.Phiinv(p))).mean()
        lo, hi = (sd, hi) if f > p else (lo, sd)
    return (lo + hi) / 2


def random_cases(cases, n, seed, f=None, levels=(0.70, 0.95)):
    """Shares of random settings in which each sentence of the answer holds.

    f given: every input is moved by up to +-f around the puzzle's own.  f None: wide settings,
    with the level of the envelopes drawn from `levels`."""
    rng = np.random.default_rng(seed)
    a = b = d = e = 0
    for _ in range(cases):
        if f is None:
            k = int(rng.integers(4, 21))
            sd = rng.uniform(0.1, 0.8, k)
            med = np.exp(rng.normal(0, 0.8, k))
            p = rng.uniform(*levels)
            r1, r2 = 0.1, 0.6
        else:
            j = lambda x: x * (1 + rng.uniform(-f, f))
            k = max(2, int(round(j(K))))
            sd = np.array([j(SG) for _ in range(k)])
            med = np.array([j(1.0) for _ in range(k)])
            p = 1 - j(1 - PB)
            r1, r2 = 0.0, j(0.6)
        g, o = rng.standard_normal((n, 1)), rng.standard_normal((n, k))
        m1, d1 = both(math.sqrt(r1) * g + math.sqrt(1 - r1) * o, med, sd, p)
        m2, d2 = both(math.sqrt(r2) * g + math.sqrt(1 - r2) * o, med, sd, p)
        a += m1 > p and m2 > p          # the money is safer than each item, twice
        b += d1 < p and d2 < p          # the dates are less safe, twice
        d += m2 < m1                    # the common cause takes safety from the money
        e += d2 > d1                    # and gives it to the dates
    return [v / cases for v in (a, b, d, e)]


def one_bad_year(q, factor, k=K, sd=SG, p=PB, n=N):
    """Another kind of common cause: in a share q of the histories EVERY item is `factor` times larger."""
    rng = np.random.default_rng(SEED + 4)
    bad = rng.random((n, 1)) < q
    x = np.exp(sd * rng.standard_normal((n, k))) * np.where(bad, factor, 1.0)
    # the budget that suffices with probability p for ONE item of this mixture
    lo, hi = 0.1, 20.0
    for _ in range(80):
        b = (lo + hi) / 2
        F = (1 - q) * m.Phi(math.log(b) / sd) + q * m.Phi(math.log(b / factor) / sd)
        lo, hi = (b, hi) if F < p else (lo, b)
    return float((x.sum(axis=1) <= k * b).mean()), float((x <= b).all(axis=1).mean())


def opposed(p=PB, sd=SG, n=N):
    """Two items pushed in OPPOSITE directions by the same cause: the dates' lower bound falls."""
    g = np.random.default_rng(SEED + 5).standard_normal(n)
    z = np.stack([g, -g], axis=1)
    return both(z, [1, 1], [sd, sd], p)


def pencil():
    """Two items: 8 with probability 0.8 and `high` with 0.2; budget 10 each."""
    rows = []
    for high in (11, 13):
        for name, joint in (("independent", {(0, 0): .64, (0, 1): .16, (1, 0): .16, (1, 1): .04}),
                            ("one cause", {(0, 0): .8, (1, 1): .2})):
            money = sum(q for (i, j), q in joint.items() if (high if i else 8) + (high if j else 8) <= 20)
            dates = joint[(0, 0)]
            rows.append([high, name, money, dates])
    return rows


def main():
    r = Report()
    r.line(f"Ten items, log-sd {SG}, each budget and each date safe at {PB}; n = {N}")
    rows, got, smp = [], {}, {}
    for rho in P["rho_grid"]:
        a, b = base(rho)
        ex = all_kept(PB, K, rho)
        got[rho], smp[rho] = (a, ex), b
        rows.append([f"{rho:.1f}", a, se(a, N), b, ex])
    r.table(["rho", "money suffices", "se", "all dates (sample)", "all dates (exact)"], rows, ["", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("0.8 to the tenth", PB ** K, ".4f")
    r.kv("largest se of the table", max(x[2] for x in rows), ".5f")
    r.line()
    r.line("Pencil version: two items, 8 with 0.8, 'high' with 0.2; budget 10 each")
    r.table(["high", "common cause", "money", "dates"], pencil(), ["", "", ".2f", ".2f"])
    r.line()
    r.line("Number of items (independent / rho 0.3), money and dates")
    r.table(["k", "money 0", "dates 0", "money 0.3", "dates 0.3"],
            [[k, base(0, 100000, SEED, k)[0], PB ** k, base(.3, 100000, SEED, k)[0], all_kept(PB, k, .3)]
             for k in (2, 3, 5, 10, 20, 40)], ["", ".3f", ".3f", ".3f", ".3f"])
    if MAIN:
        r.save(c.out("l_eighty"))

    r = Report()
    r.line("What stands when the invented inputs change?")
    r.line()
    r.line("SHAPE of the items (same coefficient of variation), money suffices")
    r.table(["shape", "rho 0", "0.3", "0.6", "1.0"],
            [[f] + [form_money(f, x) for x in (0, .3, .6, 1.0)] for f in FORMS], [""] + [".3f"] * 4)
    r.line()
    r.line("TURNING POINT: where the total is exactly as safe as each item")
    r.table(["rho", "budget level p (log-sd 0.35)", "log-sd (level 0.80)"],
            [[f"{x:.1f}", turning(x), turning_sd(x)] for x in (0.0, .3, .6)], ["", ".3f", ".2f"])
    r.line()
    r.line("BUDGET LEVEL: total money suffices, independent / rho 0.6")
    r.table(["level", "rho 0", "rho 0.6"], [[f"{p:.2f}", base(0, 100000, p=p)[0], base(.6, 100000, p=p)[0]]
                                               for p in (.5, .6, .7, .8, .9, .95)], ["", ".3f", ".3f"])
    r.line()
    r.line("ALL INPUTS moved at once (600 settings, 20000 histories each)")
    r.line("a money safer than one item   b dates less safe than one item")
    r.line("c common cause lowers money   d common cause raises dates")
    rows = []
    for f in (.10, .25, .50):
        rows.append([f"+-{100 * f:.0f} %"] + random_cases(600, 20000, SEED + 6, f))
    rows.append(["wide"] + random_cases(600, 20000, SEED + 7))
    rows.append(["wide, low"] + random_cases(600, 20000, SEED + 8, levels=(0.50, 0.95)))
    r.table(["change", "a", "b", "c", "d"], rows, [""] + [".3f"] * 4)
    r.line("wide: 4-20 items, log-sd 0.1-0.8 each, unequal sizes, level 0.70-0.95,")
    r.line("      correlation 0.1 against 0.6;  wide, low: the same with level 0.50-0.95")
    r.line("b and d are theorems for this kind of common cause: they cannot fail here")
    r.line()
    r.line("ANOTHER KIND OF COMMON CAUSE: in a share q of histories all items are")
    r.line("'factor' times larger; budgets again safe at 0.80 each")
    rows = []
    for q, fac in ((.0, 1.0), (.1, 1.5), (.25, 1.5), (.25, 2.0)):
        rows.append([f"{q:.2f}", fac] + list(one_bad_year(q, fac)))
    r.table(["q", "factor", "money", "dates"], rows, ["", ".1f", ".3f", ".3f"])
    r.line()
    a, b = opposed()
    r.line("One cause that pushes two items in OPPOSITE directions")
    r.kv("money", a, ".3f")
    r.kv("dates (0.8 x 0.8 = 0.64)", b, ".3f")
    if MAIN:
        r.save(c.out("l_firm"))
        c.publish(puz_money_0=got[0.0][0], puz_money_03=got[.3][0], puz_money_06=got[.6][0], puz_money_09=got[.9][0],
                  puz_money_1=got[1.0][0], puz_dates_0=got[0.0][1], puz_dates_03=got[.3][1], puz_dates_06=got[.6][1],
                  puz_dates_09=got[.9][1], puz_dates_03_sample=smp[.3], puz_n=N)


if __name__ == "__main__":
    main()
