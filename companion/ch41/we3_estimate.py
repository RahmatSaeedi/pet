"""WE 41-3 (E): design maturity against estimate class, and what the class means for the
probability of an overrun (A-813, A-814). Output: expected/we3_estimate.txt"""
import math
import common as c
from common import Report, m


def phi(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def main():
    v = c.reg("estimate_class")
    p = c.reg("maturity_project")
    r = Report()
    r.line("estimate class by design maturity; implied spread and overrun chance")
    # [start: solve]
    z = m.Z95
    r.line("gate (deliverables done/200)  class   range M$"
           "     sigma  P(>+20 %)")
    for g, s in zip(p["gates_fa"], p["sizes_at_gate"]):
        done = round(p["deliverables_total"] * s / 100)
        i = m.class_of(s, v["maturity_lo_pct"], v["maturity_hi_pct"])
        lo = 1 + v["low_pct"][i] / 100
        hi = 1 + v["high_pct"][i] / 100
        sig = math.log(hi / lo) / (2 * z)
        pov = 1 - phi(math.log(1.2) / sig)
        r.line(f"{done:>12d}/200 ({s:>2d} %)  {v['classes'][i]:5d}"
               f"{p['base_estimate_musd'] * lo:8.1f}"
               f"..{p['base_estimate_musd'] * hi:5.1f}{sig:8.3f}{pov:10.3f}")
    # [end: solve]
    r.save("companion/ch41/expected/we3_estimate.txt")


if __name__ == "__main__":
    main()
