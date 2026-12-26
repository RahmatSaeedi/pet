"""Lesson sec-ch43-h-options: three ways to provide for growth (retrofit when
needed, provision now, modular) as present values in three demand scenarios, and
the break-even probability of the provision premium (A-852).
Output: expected/l_h3_options.txt"""
import common as c
from common import Report, m


def main():
    r = Report()
    cst = c.m.reg("expansion_costs")
    r.kv("discount rate", cst["discount_rate"], ".2f", "1/a")
    r.kv("retrofit multiplier", cst["retrofit_multiplier"], ".2f")
    r.kv("shell premium", cst["shell_premium_fraction"], ".2f")
    r.kv("modular surcharge", cst["modular_extra_fraction"], ".2f")
    r.line()
    # [start: solve]
    rows = []
    for opt in ("retrofit", "provision", "modular"):
        row = [opt]
        for scn in ("low", "base", "high"):
            row.append(c.m.option_npv(opt, scn)[0] / 1e6)
        rows.append(row)
    # [end: solve]
    r.table(["option", "low", "base", "high"], rows, ["", ".2f", ".2f", ".2f"])
    r.line("(present value of the incremental cost, millions of currency)")
    r.line()
    for opt in ("retrofit", "provision", "modular"):
        v, p = c.m.option_npv(opt, "base")
        r.line(f"{opt:10s} base parts: " + "  ".join(f"{k} {x / 1e6:.2f}" for k, x in p.items()))
    r.line()
    prem, save, pstar = c.m.breakeven_probability(8.0)
    r.kv("premium paid now, one scanner's shell", prem, ".0f")
    r.kv("saving at year 8, present value", save, ".0f")
    r.kv("break-even probability p*", pstar, ".4f")
    for t in (4.0, 8.0, 12.0, 16.0):
        r.kv(f"  p* if needed in year {t:.0f}", c.m.breakeven_probability(t)[2], ".4f")
    probs = {"low": 0.25, "base": 0.5, "high": 0.25}
    for opt in ("retrofit", "provision", "modular"):
        ev = sum(probs[s] * c.m.option_npv(opt, s)[0] for s in probs) / 1e6
        r.kv(f"expected PV, {opt} (0.25/0.5/0.25)", ev, ".3f")
    r.save(c.OUT + "l_h3_options.txt")


if __name__ == "__main__":
    main()
