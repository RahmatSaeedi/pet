"""Lesson d-standby: two hidden trains. The mean of a product is not the
product of the means; the answer depends on when each train is tested.
Valve of Chapter 36: lambda 2e-6 per h, yearly test (8760 h)."""
import numpy as np
import common as c
import model as m
from homayoun.report import Report

LAM, T = 2.0e-6, 8760.0


def pair(beta, lam=LAM, T=T):
    """Mean probability that both trains are down, (same day, staggered), to
    first order. Common part: a common failure takes both trains. Same-day
    tests leave the pair down for T/2 on average, beta lam T/2. With tests
    half an interval apart one of the two is tested within T/2 and repaired,
    so the pair is down for T/4 on average, beta lam T/4."""
    x, k = lam * T, (1 - beta) ** 2
    return k * x * x / 3 + beta * x / 2, k * 5 * x * x / 24 + beta * x / 4


def pair_exact(beta, staggered, lam=LAM, T=T, n=200000):
    """The same average without the first-order step, by a midpoint sum."""
    H = T / 2 if staggered else T
    s = (np.arange(n) + 0.5) * H / n
    ind = lambda t: -np.expm1(-(1 - beta) * lam * t)
    a = ind(s)
    b = 1 - (1 - ind(s + H)) * np.exp(-beta * lam * H) if staggered else a
    return float((1 - np.exp(-beta * lam * s) * (1 - a * b)).mean())


def simulate(beta, staggered, n, rng, lam=LAM, T=T, chunk=2_000_000):
    """Monte Carlo of the same model without the first-order step: draw the
    failure times of one interval, repair a train at its own test only.
    Returns mean and standard error of the share of time both are down."""
    H = T / 2 if staggered else T            # window with no test inside it
    tot = sq = 0.0
    done = 0
    while done < n:
        k = min(chunk, n - done)
        a = rng.exponential(1 / ((1 - beta) * lam), k)
        b = rng.exponential(1 / ((1 - beta) * lam), k)
        com = rng.exponential(1 / (beta * lam), k)
        if staggered:                        # b was last tested T/2 before the window
            b = np.maximum(b - H, 0.0)
            b = np.where(rng.random(k) < -np.expm1(-beta * lam * H), 0.0, b)
        down = np.clip(H - np.minimum(np.maximum(a, b), com), 0.0, None) / H
        tot += down.sum()
        sq += (down * down).sum()
        done += k
    mean = tot / n
    return mean, float(np.sqrt((sq / n - mean * mean) / n))


def mean_product(shift, lam=LAM, T=T, n=200000):
    """Average of q1(t) q2(t) over one interval, train 2 tested shift*T later."""
    t = (np.arange(n) + 0.5) * T / n
    q1 = -np.expm1(-lam * t)
    q2 = -np.expm1(-lam * ((t - shift * T) % T))
    return float((q1 * q2).mean())


def imperfect(c_found, T_over, lam=LAM, T=T):
    """Mean unavailability when a test finds only a share of the failures and
    an overhaul every T_over hours finds all."""
    return c_found * lam * T / 2 + (1 - c_found) * lam * T_over / 2


def main():
    r = Report()
    x = LAM * T
    r.kv("lambda T", x, ".5f")
    r.kv("one train, lambda T/2", x / 2, ".5f")
    r.kv("one train, exact", m.q_mean_periodic(LAM, T), ".5f")
    r.kv("product of the means", (x / 2) ** 2, ".3e")
    r.kv("same day, (lambda T)^2/3", x * x / 3, ".3e")
    r.kv("same day, integrated", mean_product(0.0), ".3e")
    r.kv("half an interval apart, 5(lambda T)^2/24", 5 * x * x / 24, ".3e")
    r.kv("half an interval apart, integrated", mean_product(0.5), ".3e")
    r.kv("same day / product of the means", (x * x / 3) / (x / 2) ** 2, ".4f")
    r.kv("apart / product of the means", (5 * x * x / 24) / (x / 2) ** 2, ".4f")
    r.kv("worst moment, same day, (lambda T)^2", x * x, ".3e")
    r.kv("worst moment, apart, (lambda T)^2/2", x * x / 2, ".3e")
    r.line()
    r.kv("test finds 90 %, overhaul every 10 a", imperfect(0.9, 87600.0), ".5f")
    r.kv("  over the perfect test", imperfect(0.9, 87600.0) / (x / 2), ".2f")
    r.line()
    n = 100_000_000
    for i, beta in enumerate((c.BETA,)):
        s, g = pair(beta)
        r.line(f"with a common cause, beta = {beta:g}; N = {n} intervals per row")
        r.kv("common part, same day, beta lambda T/2", beta * x / 2, ".3e")
        r.kv("common part, staggered, beta lambda T/4", beta * x / 4, ".3e")
        for lab, val, stag in (("same day", s, False), ("staggered", g, True)):
            mc, se = simulate(beta, stag, n, c.rng(20 + stag))
            r.kv(f"both down, {lab}, first order", val, ".3e")
            ex = pair_exact(beta, stag)
            r.kv("  without the first-order step", ex, ".3e")
            r.kv("  Monte Carlo", mc, ".3e")
            r.kv("  standard error", se, ".1e")
        r.kv("staggered / same day", g / s, ".3f")
        c.publish(stag_mc=mc, stag_se=se, stag_f=ex, stag_n=n)
    c.publish(two_same=mean_product(0.0), two_same_f=x * x / 3)
    r.save(c.out("l_twotrain"))


if __name__ == "__main__":
    main()
