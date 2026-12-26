"""WE 43-2 (D): campus space programme and the effect of the expansion area and
of the net-to-gross uncertainty on the site area (A-850, A-851, A-852).
Output: expected/we2_space.txt"""
import common as c
from common import Report, m


def main():
    s = c.m.reg("space_programme")
    rows, ratio = c.m.space()
    a_s = c.m.reg("expansion_costs")["expansion_area_per_scanner_m2"]
    r = Report()
    # [start: solve]
    def totals(shift=0.0, extra=0.0):
        g, f = 0.0, 0.0
        for code, net, eta, _, fl, _ in rows:
            gross = net / (eta + shift) + (extra if code == "T" else 0.0)
            g += gross
            f += gross / fl
        return g, f, f * ratio
    base = totals()
    grown = totals(extra=(c.m.scanners_needed("high", 20) - 2) * a_s)
    low, high = totals(-0.05), totals(+0.05)
    # [end: solve]
    r.table(["case", "gross m2", "footprint m2", "site m2"],
            [["base", *base], ["high growth added to T", *grown],
             ["eta - 0.05 everywhere", *low], ["eta + 0.05 everywhere", *high]],
            ["", ".0f", ".0f", ".0f"])
    r.line()
    r.kv("added gross, high growth", grown[0] - base[0], ".0f", "m2")
    r.kv("site growth", grown[2] / base[2] - 1, ".4f")
    r.kv("gross spread for eta +-0.05", (low[0] - high[0]) / base[0], ".4f")
    r.kv("site area, base", base[2] / 1e4, ".2f", "ha")
    r.kv("T gross / T net", rows[4][3] / rows[4][1], ".4f")
    r.save(c.OUT + "we2_space.txt")


if __name__ == "__main__":
    main()
