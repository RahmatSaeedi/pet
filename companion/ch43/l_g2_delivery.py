"""Lesson sec-ch43-g-delivery: the decay clock sets the service radius; vans
and activity to ship to the three register hospitals (A-849, A-010).
Output: expected/l_g2_delivery.txt"""
import math
import common as c
from common import Report, m


def main():
    d = c.m.reg("delivery")
    out, thalf = c.m.deliveries()
    r = Report()
    r.kv("F-18 half-life", thalf, ".2f", "min")
    r.kv("allowed decay factor", d["max_decay_factor"], ".1f")
    r.kv("longest allowed transit", c.m.max_range_min(), ".2f", "min")
    r.line()
    # [start: solve]
    rows = []
    for h in out:
        f_inj = [2.0 ** ((h["t_min"] + 30 + 30 * k) / thalf)
                 for k in range(h["n"])]
        ok = "yes" if h["ok"] else "NO"
        rows.append([h["key"], h["km"], h["t_min"], h["n"], h["f_arrive"],
                     max(f_inj), h["a_ship"] / 1000.0, ok])
    # [end: solve]
    r.table(["site", "km", "min", "n", "f_arr", "f_last", "GBq", "<=limit"], rows,
            ["", ".0f", ".0f", "d", ".3f", ".3f", ".2f", ""])
    r.line("(f_arr at arrival; f_last at last injection; GBq at departure)")
    r.line()
    r.kv("vans needed (one per site)", sum(h["vans"] for h in out), "d")
    r.kv("vans available", d["vans_available"], "d")
    vd = sum(h["n"] for h in out)
    r.kv("external doses per day", vd, "d")
    r.kv("vehicle trips at the gate, out + back", 2 * sum(h["vans"] for h in out), "d")
    r.kv("total activity at departure", sum(h["a_ship"] for h in out) / 1000.0, ".2f", "GBq")
    r.save(c.OUT + "l_g2_delivery.txt")


if __name__ == "__main__":
    main()
