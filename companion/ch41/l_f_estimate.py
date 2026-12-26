"""Lesson sec-ch41-f-estimate: the estimate class as a function of design maturity (A-813,
tag b: read from a secondary summary of AACE RP 18R-97). Output: expected/l_f_estimate.txt"""
import math
import common as c
from common import Report, m


def main():
    v = c.reg("estimate_class")
    r = Report()
    r.line("estimate class, maturity band, indicative range (secondary summary)")
    r.line()
    # [start: solve]
    r.line("class  maturity %    low %  high %  width %  mid maturity %")
    mid, wid = [], []
    for i, k in enumerate(v["classes"]):
        lo, hi = v["maturity_lo_pct"][i], v["maturity_hi_pct"][i]
        w = v["high_pct"][i] - v["low_pct"][i]
        md = (lo + hi) / 2.0
        mid.append(md)
        wid.append(float(w))
        r.line(f"{k:5d}{lo:6d}-{hi:<5d}{v['low_pct'][i]:7d}"
               f"{v['high_pct'][i]:8d}{w:9d}{md:13.1f}")
    a, b = m.fit_loglog(mid, wid)
    r.line()
    r.kv("fit ln(width) = a + b ln(maturity): a", a, ".4f")
    r.kv("b", b, ".4f")
    r.kv("width at 10 % maturity (fit)", math.exp(a) * 10 ** b, ".1f")
    r.kv("width at 50 % maturity (fit)", math.exp(a) * 50 ** b, ".1f")
    # [end: solve]
    p = c.reg("maturity_project")
    r.line()
    r.line("project of A-814: base estimate 40 M$ (teaching)")
    r.line("gate            maturity %  class  range  M$")
    for g, s in zip(p["gates_fa"], p["sizes_at_gate"]):
        i = m.class_of(s, v["maturity_lo_pct"], v["maturity_hi_pct"])
        lo = p["base_estimate_musd"] * (1 + v["low_pct"][i] / 100)
        hi = p["base_estimate_musd"] * (1 + v["high_pct"][i] / 100)
        r.line(f"{s:>20d}{v['classes'][i]:7d}{lo:8.1f} .. {hi:6.1f}")
    r.save("companion/ch41/expected/l_f_estimate.txt")


if __name__ == "__main__":
    main()
