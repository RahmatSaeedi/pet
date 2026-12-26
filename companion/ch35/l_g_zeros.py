"""Lesson sec-ch35-g-zeros: twelve monthly readings, those below the decision
threshold written as "zero", and what each way of filling the gap does to the
year's sum. Closed form and an own simulation. Output: expected/l_g_zeros.txt,
diagrams/data/ch35-zeros.csv"""
import math
import random
import common as c
from common import Report, m, data
from homayoun.report import write_csv

N = 12


def setup():
    s_net = data.reg("ch35.monitoring")["badge_reading_sigma_mSv"] * math.sqrt(2.0)
    return s_net, m.critical_level(s_net)


# [start: solve]
def expected_sum(d, fill, s_net, lc, n=N):
    """Mean yearly sum when a reading below lc is replaced by `fill`."""
    z = (lc - d) / s_net
    phi = math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    p_above = 1.0 - m.norm_cdf(z)
    return n * (d * p_above + s_net * phi + fill * (1.0 - p_above))


def hidden_per_month(s_net, lc, n=N, chance=0.05):
    """Equal monthly dose at which n readings are all below lc with the
    stated probability (bisection)."""
    lo, hi = 0.0, 10.0 * s_net
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if m.norm_cdf((lc - mid) / s_net) ** n > chance else (lo, mid)
    return 0.5 * (lo + hi)


def all_below_correlated(d, rho, s_net, lc, n=N, steps=4000):
    """Chance that n readings with the same dose d are all below lc when their
    noises share a part: noise = s (sqrt(rho) common + sqrt(1-rho) own)."""
    h, tot = 16.0 / steps, 0.0
    for i in range(steps + 1):
        u = -8.0 + i * h
        w = 0.5 if i in (0, steps) else 1.0
        inner = (lc - d - s_net * math.sqrt(rho) * u) / (s_net * math.sqrt(1.0 - rho))
        tot += w * math.exp(-0.5 * u * u) * m.norm_cdf(inner) ** n
    return tot * h / math.sqrt(2.0 * math.pi)


def hidden_correlated(rho, s_net, lc, n=N, chance=0.05):
    """The yearly dose with that chance of n zeros (bisection)."""
    if rho >= 1.0:                       # one common noise: one reading, n times
        return n * m.detection_limit(s_net)
    lo, hi = 0.0, 10.0 * s_net
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if all_below_correlated(mid, rho, s_net, lc, n) > chance else (lo, mid)
    return n * 0.5 * (lo + hi)
# [end: solve]


def simulate(d, s_net, lc, years=20000, seed=351):
    """Yearly sums by four rules: 0, lc/2, lc, and the reading itself."""
    rng = random.Random(seed)
    out = [[], [], [], []]
    for _ in range(years):
        x = [rng.gauss(d, s_net) for _ in range(N)]
        for k, fill in enumerate((0.0, 0.5 * lc, lc)):
            out[k].append(sum(v if v > lc else fill for v in x))
        out[3].append(sum(x))
    stat = []
    for s in out:
        mean = sum(s) / years
        stat.append((mean, math.sqrt(sum((v - mean) ** 2 for v in s) / (years - 1))))
    return stat


def main():
    s_net, lc = setup()
    r = Report()
    r.kv("sigma_net (mSv)", s_net, ".5f")
    r.kv("L_C (mSv)", lc, ".5f")
    r.line()
    r.line("mean yearly sum by rule (closed form), equal monthly dose")
    rows = []
    for d in (0.0, 0.01, 0.02, 0.03, 0.05, 0.10):
        e = [expected_sum(d, f, s_net, lc) for f in (0.0, 0.5 * lc, lc)]
        rows.append([d, 12 * d] + e + [m.norm_cdf((lc - d) / s_net) ** N])
    r.table(["month", "true/a", "zero", "half LC", "LC", "P(12 zeros)"], rows,
            [".2f", ".2f", ".3f", ".3f", ".3f", ".4f"])
    r.line()
    r.line("simulation, 20000 years each: mean (standard deviation) of the yearly sum")
    rows = []
    for d in (0.0, 0.02, 0.05, 0.10):
        st = simulate(d, s_net, lc)
        rows.append([12 * d] + [v for pair in st for v in pair])
    r.table(["true/a", "zero", "sd", "half", "sd", "LC", "sd", "raw", "sd"], rows,
            [".2f"] + [".3f"] * 8)
    r.line()
    r.line("noise shared between the months: dose with 5 percent chance of 12 zeros")
    r.table(["correlation", "mSv/a"], [[q, hidden_correlated(q, s_net, lc)] for q in (0.0, 0.1, 0.25, 0.5, 0.9, 1.0)], [".2f", ".3f"])
    r.kv("half L_C rule at 0.5, 0.7, 0.9 mSv/a", "  ".join(f"{expected_sum(y / N, 0.5 * lc, s_net, lc):.3f}" for y in (0.5, 0.7, 0.9)), "")
    write_csv("diagrams/data/ch35-zeros.csv", ["true_a", "zero", "half", "full"],
              [[0.02 * i] + [expected_sum(0.02 * i / N, f, s_net, lc) for f in (0.0, 0.5 * lc, lc)]
               for i in range(0, 61)])
    r.save("companion/ch35/expected/l_g_zeros.txt")


if __name__ == "__main__":
    main()
