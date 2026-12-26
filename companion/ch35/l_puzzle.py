"""The chapter's puzzle: a badge that says "zero" twelve times. How much can
the year hide? Output: expected/l_puzzle.txt; plot data
diagrams/data/ch35-answer.csv, ch35-year.csv"""
import math
import random
import common as c
from common import Report, m, data
from homayoun.report import write_csv
from l_g_zeros import setup, hidden_per_month, expected_sum, N

TRUE_YEAR = 0.18        # invented, mSv: 0.015 in each month


# [start: solve]
def p_all_zero(year, s_net, lc, months=N):
    """Chance of N zeros when `year` is spread equally over `months` months."""
    p = m.norm_cdf((lc - year / months) / s_net) ** months
    return p * m.norm_cdf(lc / s_net) ** (N - months)


def hidden_year(s_net, lc, months, chance=0.05):
    """Largest yearly dose, in `months` equal months, with that chance."""
    lo, hi = 0.0, 5.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if p_all_zero(mid, s_net, lc, months) > chance else (lo, mid)
    return 0.5 * (lo + hi)
# [end: solve]


def a_year(s_net, lc):
    """First simulated year of the invented worker with twelve readings below
    L_C. The selection is stated in the text."""
    rng = random.Random(35)
    tries = 0
    while True:
        tries += 1
        x = [rng.gauss(TRUE_YEAR / N, s_net) for _ in range(N)]
        if max(x) < lc:
            return x, tries


def main():
    s_net, lc = setup()
    r = Report()
    r.kv("P(12 zeros) with no dose at all", p_all_zero(0.0, s_net, lc), ".3f")
    r.kv("P(12 zeros) with the invented 0.18 mSv", p_all_zero(TRUE_YEAR, s_net, lc), ".3f")
    d = hidden_per_month(s_net, lc)
    r.kv("equal monthly dose, 5 percent chance of 12 zeros (mSv)", d, ".4f")
    r.kv("the same per year (mSv)", 12 * d, ".3f")
    r.kv("the same per year, 50 percent chance (mSv)", 12 * hidden_per_month(s_net, lc, chance=0.5), ".3f")
    r.kv("z of the monthly condition", (lc - d) / s_net, ".3f")
    r.kv("P of one month zero at that dose", 0.05 ** (1 / 12), ".4f")
    r.kv("12 x L_D (mSv)", 24 * lc, ".3f")
    r.line()
    r.line("the same dose concentrated in k months: largest hidden year, 5 percent")
    r.table(["k", "mSv/a"], [[k, hidden_year(s_net, lc, k)] for k in (1, 2, 3, 6, 12)], ["d", ".3f"])
    r.line()
    for f, nm in ((0.0, "0"), (0.5, "L_C/2"), (1.0, "L_C")):
        r.kv(f"twelve zeros written as {nm} (mSv/a)", 12 * f * lc, ".3f")
    x, tries = a_year(s_net, lc)
    r.line()
    r.kv("simulated years until one with 12 zeros", tries, "d")
    r.line("its net readings (mSv):")
    r.line(" ".join(f"{v:+.3f}" for v in x[:6]))
    r.line(" ".join(f"{v:+.3f}" for v in x[6:]))
    r.kv("sum of the readings kept (mSv)", sum(x), ".3f")
    r.kv("sigma of that sum (mSv)", s_net * math.sqrt(N), ".3f")
    z = (lc - TRUE_YEAR / N) / s_net
    phi = math.exp(-0.5 * z * z) / math.sqrt(2 * math.pi)
    r.kv("mean sum of years selected for 12 zeros, 0.18 true (mSv)",
         N * (TRUE_YEAR / N - s_net * phi / m.norm_cdf(z)), ".3f")
    r.line()
    e = c.effective_per_kerma("AP") / c.hp10_per_kerma()
    r.kv("hidden year as effective dose, front (mSv)", 12 * d * e, ".3f")
    r.kv("hidden year / constraint 3 mSv", 12 * d / 3.0, ".3f")
    r.line()
    r.line("two workplaces of 100 people, each person either 0 or 0.30 mSv a year")
    p0, p3 = p_all_zero(0.0, s_net, lc), p_all_zero(0.30, s_net, lc)
    for n3 in (10, 90):
        a0, a3 = (100 - n3) * p0, n3 * p3
        r.kv(f"{n3} people with 0.30: zero records with 0, with 0.30, share",
             f"{a0:.1f}  {a3:.1f}  {a3 / (a0 + a3):.3f}", "")
    r.line()
    passes = 18 * data.reg("ch35.workflow")["work_days"]
    each = TRUE_YEAR * 1000.0 / passes
    rate = m.point_rate(c.gamma_f18(), 250.0, 1.0) * c.patient_factor() * c.hp10_per_kerma()
    r.kv("passes a year, badge dose of each (uSv)", f"{passes:.0f}  {each:.3f}", "")
    r.kv("badge rate at 1 m from a fresh patient (uSv/h)", rate, ".1f")
    r.kv("seconds at 1 m that give it", each / rate * 3600.0, ".1f")
    write_csv("diagrams/data/ch35-answer.csv", ["year", "p12", "p1"],
              [[0.01 * i, p_all_zero(0.01 * i, s_net, lc), p_all_zero(0.01 * i, s_net, lc, 1)] for i in range(0, 61)])
    write_csv("diagrams/data/ch35-year.csv", ["month", "net"], [[i + 1, v] for i, v in enumerate(x)])
    r.save("companion/ch35/expected/l_puzzle.txt")


if __name__ == "__main__":
    main()
