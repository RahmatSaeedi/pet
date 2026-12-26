r"""Chapter 69: the hand calculations of the lessons that the older programs do not print.
The puzzle by hand (normal curve), the pencil items, the other reading of the class band, the campus network
under a common cause, and the point where the staged plan stops being the best.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch69/l_lessons.py"""
import math

import numpy as np

import common as c
import l_eighty as pz
import l_opt as opt
import model as m
from homayoun.report import Report

MEDS, SDS = [v for _, v in c.CBS["lines"]], c.UNC["line_log_sd"]
MAIN = __name__ == "__main__"
c.WRITE = MAIN


# [start: hand]
def by_hand(rho, k=pz.K, s=pz.SG, p=pz.PB):
    """P(total suffices) from the normal curve: mean, sd and correlation of the items only."""
    mean = math.exp(s * s / 2)
    sd = mean * math.sqrt(math.exp(s * s) - 1)
    corr = (math.exp(rho * s * s) - 1) / (math.exp(s * s) - 1)
    budget = k * math.exp(s * m.Phiinv(p))
    sd_sum = k * sd * math.sqrt(corr + (1 - corr) / k)
    z = (budget - k * mean) / sd_sum
    return mean, sd, corr, budget, sd_sum, z, m.Phi(z)
# [end: hand]


# [start: rules]
def money80(meds, sds, rho=0.0, p=0.80):
    """Hand rule for money: mean and sd of each lognormal item, equation (varrho), then the normal curve."""
    mu = [a * math.exp(s * s / 2) for a, s in zip(meds, sds)]
    sd = [u * math.sqrt(math.exp(s * s) - 1) for u, s in zip(mu, sds)]
    var = sum(x * x for x in sd) + rho * (sum(sd) ** 2 - sum(x * x for x in sd))
    return mu, sd, sum(mu), math.sqrt(var), sum(mu) + m.Phiinv(p) * math.sqrt(var)


def date80(med, sd, n, p=0.80):
    """Hand rule for a day: n equal parallel independent tasks, all done with probability p."""
    one = p ** (1.0 / n)
    return one, m.Phiinv(one), med * math.exp(sd * m.Phiinv(one)), med * math.exp(sd * m.Phiinv(p))
# [end: rules]


def rel(rho, n):
    """Relative spread of the sum of n equal items over that of one item."""
    return math.sqrt(rho + (1 - rho) / n)


def pg(g, rho, p=pz.PB):
    """Chance that one task is on time in a year whose common cause has the value g."""
    return m.Phi((m.Phiinv(p) - math.sqrt(rho) * g) / math.sqrt(1 - rho))


def main():
    r = Report()
    r.line("The puzzle by hand: normal curve with the mean, sd and correlation")
    r.table(["rho", "mean", "sd", "corr", "budget", "sd of sum", "z", "P"],
            [[f"{x:.1f}"] + list(by_hand(x)) for x in (0, .3, .6, .9, 1.0)], [""] + [".4f"] * 7)
    r.line()
    r.line("Relative spread of a sum of n equal items over that of one item")
    r.table(["n", "rho 0", "0.3", "0.6", "1"], [[n] + [rel(x, n) for x in (0, .3, .6, 1)] for n in (1, 2, 5, 10, 20, 100)],
            [""] + [".3f"] * 4)
    r.line()
    r.kv("each of ten must reach, for 0.80 together", 0.8 ** 0.1, ".4f")
    r.kv("   and for five", 0.8 ** 0.2, ".4f")
    r.line()
    r.line("Class 3 band on the base estimate, two readings")
    i3 = c.CLS["class_no"].index(3)
    lo, hi = c.CLS["low"][i3], c.CLS["high"][i3]
    E = 17.388
    for conf in (0.80, 0.90):
        s, med = m.lognormal_from_band(lo, hi, conf)
        q = m.ln_quantile(med, s, 0.8)
        r.line(f"  interval {conf:.2f}: sigma {s:.4f}  P(X>E) {m.p_exceed_estimate(med, s):.4f}  P80/E {q:.4f}"
               f"  contingency {E * (q - 1):.3f}")
    r.line()
    F = c.C5["capex"]["B"] * 1e6 * m.crf(.08, 20) + c.C5["fixed"]["B"] * 1e6
    r.kv("annual fixed cost, option B", F, ".0f", "cu")
    r.kv("crf(0.08, 20)", m.crf(.08, 20), ".5f")
    r.kv("crf(0.05, 20)", m.crf(.05, 20), ".5f")
    r.line()
    r.line("Staged plan against the large one: where do they tie?")
    V, SC = opt.V, opt.SC
    gap = {s: V[s]["staged"] - V[s]["large"] for s in SC}
    r.kv("gap low, base, high", "  ".join(f"{gap[s]:+.3f}" for s in SC))
    ph = (SC["low"][0] * gap["low"] + (1 - SC["low"][0]) * gap["base"]) / (gap["base"] - gap["high"])
    r.kv("p(high), p(low) stays 0.30", ph, ".3f")
    a, b = SC["base"][0] / .7, SC["high"][0] / .7
    rest = a * gap["base"] + b * gap["high"]
    r.kv("p(low), others in proportion", -rest / (gap["low"] - rest), ".3f")
    r.line()
    r.line("The two rules by hand on small cases")
    for name, a, s, x in (("six items of the campus", MEDS, SDS, 0.0), ("   correlation 0.3", MEDS, SDS, 0.3),
                          ("four items, median 5, sigma 0.30", [5.0] * 4, [.3] * 4, 0.0),
                          ("   correlation 0.3", [5.0] * 4, [.3] * 4, 0.3)):
        mu, sd, M, S_, q = money80(a, s, x)
        r.line(f"  {name}")
        r.line("      means " + " ".join(f"{u:.3f}" for u in mu))
        r.line("      sds   " + " ".join(f"{u:.3f}" for u in sd))
        r.line(f"      mean of sum {M:.3f}  sd of sum {S_:.3f}  money for 0.80 {q:.3f}")
    r.kv("four single envelopes at 0.80", 4 * 5 * math.exp(.3 * m.Phiinv(.8)), ".3f")
    for med, s, n in ((100, .25, 10), (100, .20, 3)):
        one, zz, q, q1 = date80(med, s, n)
        r.line(f"  {n} tasks, {med} d, sigma {s:.2f}: each {one:.4f}, z {zz:.3f}, day {q:.1f}; one {q1:.1f}")
    rng = np.random.default_rng(69031)
    X = m.sample_lines(rng, [5.0] * 4, [.3] * 4, 0.0, 400000).sum(axis=1)
    Y = m.sample_lines(rng, [5.0] * 4, [.3] * 4, 0.3, 400000).sum(axis=1)
    T = m.sample_lines(rng, [100.0] * 3, [.2] * 3, 0.0, 400000).max(axis=1)
    r.line("  simulated: " + "  ".join(f"{float(np.quantile(v, .8)):.2f}" for v in (X, Y, T)) + " (money, rho 0.3, day)")
    r.kv("correlation of the costs, sigma 0.35, 0.3 of logs", by_hand(.3)[2], ".4f")
    r.line()
    r.line("How safe is one task in a year of state g (sigma cancels), correlation 0.3?")
    r.table(["g", "one task", "all ten"], [[f"{g:+d}", pg(g, .3), pg(g, .3) ** 10] for g in (-1, 0, 1)], ["", ".3f", ".3f"])
    r.kv("mean of p(g) to the tenth", pz.all_kept(.8, 10, .3), ".4f")
    r.line()
    r.line("Class 3 to class 2, same base estimate: contingency and MEAN cost")
    for k in (3, 2):
        i = c.CLS["class_no"].index(k)
        s, med = m.lognormal_from_band(c.CLS["low"][i], c.CLS["high"][i], .8)
        r.line(f"  class {k}: mean {E * m.ln_mean(med, s):.3f}   cont. 0.80 {E * (m.ln_quantile(med, s, .8) - 1):.3f}")
    r.line()
    r.line("Inflation by two roads: nominal 0.08, inflation 0.03, one unit after 30 a")
    rr = m.real_rate(.08, .03)
    r.kv("real rate", rr, ".5f")
    r.kv("constant money at the real rate", m.pv(1, rr, 30), ".4f")
    r.kv("money of the day at the nominal rate", 1.03 ** 30 * m.pv(1, .08, 30), ".4f")
    r.kv("mixed up: constant money at the nominal rate", m.pv(1, .08, 30), ".4f")
    r.line()
    r.line("The staged plan in the high future: why it stays behind the large one")
    r.kv("9 Mcu of year three today", 9 / 1.08 ** 3, ".3f", "Mcu")
    r.kv("building dearer today", 8 + 9 / 1.08 ** 3 - 14, ".3f", "Mcu")
    r.kv("doses not sold in three years", (5.8 - 1.8) * m.annuity(.08, 3), ".3f", "Mcu")
    r.kv("large minus staged, high future", V["high"]["large"] - V["high"]["staged"], ".3f", "Mcu")
    r.kv("staged minus large, low future", V["low"]["staged"] - V["low"]["large"], ".3f", "Mcu")
    big = lambda pl: pl * V["low"]["large"] + (1 - pl - SC["high"][0]) * V["base"]["large"] + SC["high"][0] * V["high"]["large"]
    stg = lambda pl: pl * V["low"]["staged"] + (1 - pl - SC["high"][0]) * V["base"]["staged"] + SC["high"][0] * V["high"]["staged"]
    lo_, hi_ = 0.0, .3
    for _ in range(60):
        mid = (lo_ + hi_) / 2
        lo_, hi_ = (mid, hi_) if big(mid) > stg(mid) else (lo_, mid)
    r.kv("p(low) at the tie, the rest to the middle", lo_, ".3f")
    always = {s: -8 - 9 / 1.08 ** 3 + 1.8 * m.annuity(.08, 3) if s != "low" else -8 - 9 / 1.08 ** 3 + 1.0 * m.annuity(.08, 3) for s in SC}
    run = {s: min(SC[s][1], 20000) * 400 / 1e6 - 2.2 for s in SC}
    r.kv("mean if we ALWAYS enlarge", sum(SC[s][0] * (always[s] + run[s] * (m.annuity(.08, 20) - m.annuity(.08, 3))) for s in SC), ".2f", "Mcu")
    if MAIN:
        r.save(c.out("l_lessons"))


if __name__ == "__main__":
    main()
