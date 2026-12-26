"""Lesson l_wilks: runs needed so that an order statistic of n code runs
bounds a quantile of the output with a stated confidence (closed form), and
the confidence of the maximum of n runs against n."""
import common as c
from homayoun.report import Report

m = c.own


def main():
    r = Report()
    r.line("Order statistics: runs needed so that the r-th largest of n runs")
    r.line("bounds the gamma-quantile of the output with confidence beta")
    rows = []
    for g, b in ((0.95, 0.95), (0.95, 0.90), (0.99, 0.95), (0.90, 0.90),
                 (0.95, 0.99)):
        rows.append([g, b, m.wilks_order(g, b, 1), m.wilks_order(g, b, 2),
                     m.wilks_order(g, b, 3)])
    r.table(["gamma", "beta", "n (r=1)", "n (r=2)", "n (r=3)"], rows,
            [".2f", ".2f", "d", "d", "d"])
    r.line()
    r.line("Confidence that the maximum of n runs bounds the 95th percentile")
    rows = [[n, m.wilks_confidence(n, 0.95, 1), 1 - 0.95 ** n]
            for n in (10, 20, 30, 45, 58, 59, 60, 100)]
    r.table(["n", "binomial sum", "1 - gamma^n"], rows, ["d", ".5f", ".5f"])
    r.line("(the two columns are the same formula for r = 1: consistency)")
    r.save(c.out("l_wilks"))



if __name__ == "__main__":
    main()
