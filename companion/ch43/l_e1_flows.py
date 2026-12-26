"""Lesson sec-ch43-e-flows: the six flows, their trip totals and cost weights;
the product weight is built from the F-18 decay constant (A-841, A-842).
Output: expected/l_e1_flows.txt"""
import common as c
from common import Report, m


def main():
    r = Report()
    # [start: solve]
    w, (wp, t_min, lam) = c.m.weights(), (c.m.product_weight())
    tot = {f: 0.0 for f in c.m.FLOWS}
    cnt = {f: 0 for f in c.m.FLOWS}
    for f, i, j, n in c.m.flow_pairs():
        tot[f] += n
        cnt[f] += 1
    rows = [[f, cnt[f], tot[f], w[f]] for f in c.m.FLOWS]
    # [end: solve]
    r.table(["flow", "pairs", "trips/d", "weight"], rows, ["", "d", ".0f", ".3f"])
    r.line()
    r.kv("F-18 half-life", c.data.half_life("F-18", "min"), ".2f", "min")
    r.kv("lambda", lam * 60.0, ".5f", "1/h")
    r.kv("transit time per module", t_min, ".2f", "min")
    r.kv("fraction lost per module", 1 - 2.718281828459045 ** (-lam * t_min), ".5f")
    r.kv("dose value (A-842)", c.m.reg("flow_weights")["product_dose_value"], ".0f")
    r.kv("product weight", wp, ".4f")
    r.line()
    for k in (1, 2, 3, 4):
        r.kv(f"activity left after {k} modules", 2.718281828459045 ** (-lam * t_min * k), ".5f")
    r.save(c.OUT + "l_e1_flows.txt")


if __name__ == "__main__":
    main()
