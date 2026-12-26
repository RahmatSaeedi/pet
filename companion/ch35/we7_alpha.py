"""WE 35-7 (E): how much of the decision depends on alpha. Output:
expected/we7_alpha.txt"""
import math
import common as c
from common import Report, m, data
import alara_opts as ao


# [start: solve]
def bands():
    rows, alpha, crf = ao.options()
    by = {o["name"]: o for o in rows}
    be = {}
    for a, b in (("none", "A"), ("A", "B"), ("B", "C")):
        dC = by[b]["annual"] - by[a]["annual"]
        dS = by[a]["S_pmSv"] - by[b]["S_pmSv"]
        be[a + "->" + b] = m.break_even_alpha(dC, dS) * 1000.0  # /p-Sv
    return be
# [end: solve]


def main():
    be = bands()
    r = Report()
    for k, v in be.items():
        r.kv(f"break-even alpha {k} (per p-Sv)", v, ".0f")
    lo, hi = be["none->A"], be["A->B"]
    r.kv("band where wall A is the optimum: from", lo, ".0f")
    r.kv("                                 to", hi, ".0f")
    r.kv("width of the band (factor hi/lo)", hi / lo, ".2f")
    r.kv("decades covered", math.log10(hi / lo), ".3f")
    r.kv("band as share of a 3-decade sweep (log scale)", math.log10(hi / lo) / 3.0, ".3f")
    r.line()
    alpha = data.reg("ch35.alara_value")["alpha_per_person_Sv"]
    r.kv("teaching alpha / lower edge", alpha / lo, ".2f")
    r.kv("upper edge / teaching alpha", hi / alpha, ".2f")
    r.kv("alpha as multiple of A->B break-even", alpha / hi, ".3f")
    r.line()
    r.line("alpha if the real value is 10x higher / lower than the teaching one")
    for fac in (0.1, 10.0):
        a = alpha * fac
        pick = "A" if lo < a < hi else ("B" if hi < a < be["B->C"] else
                                        ("A (cost alone says none; the constraint forbids it)"
                                         if a < lo else "C"))
        r.kv(f"alpha x {fac}", a, ".0f")
        r.line(f"   best wall: {pick}")
    r.line()
    r.line("alpha lognormal, median 1e5, geometric sd 3: chance of each band")
    s = math.log(3.0)
    cut = lambda x: m.norm_cdf(math.log(x / alpha) / s)
    r.kv("below the lower edge", cut(lo), ".3f")
    r.kv("inside the band of wall A", cut(hi) - cut(lo), ".3f")
    r.kv("above the upper edge", 1.0 - cut(hi), ".3f")
    r.line()
    r.line("with the share 0.9 mSv/a: no wall and A are out")
    r.kv("B is the cheapest up to alpha", be["B->C"], ".0f")
    r.kv("chance of that with the same lognormal", cut(be["B->C"]), ".4f")
    r.save("companion/ch35/expected/we7_alpha.txt")


if __name__ == "__main__":
    main()
