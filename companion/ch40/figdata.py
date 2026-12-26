"""Plot data of the figures (diagrams/data/ch40-*.csv)."""
import numpy as np
import common as c
from common import m
from homayoun.report import write_csv
import wall as W

D = "diagrams/data/ch40-"


def main():
    p = c.reg("chain_links")["reference_p"]
    write_csv(D + "chain.csv", ["n", "product", "bound", "weakest"],
              [(n, m.chain_product([p] * n), m.chain_bonferroni([p] * n), p) for n in range(1, 21)])
    write_csv(D + "sample.csv", ["n", "f02", "f05", "f10"],
              [(n, *(0.98 ** n, 0.95 ** n, 0.90 ** n)) for n in range(0, 161, 2)])
    v = c.reg("psr")
    R, a = v["review_cost"], v["cost_per_change_year"] * v["changes_per_year"]
    write_csv(D + "interval.csv", ["T", "review", "waiting", "total"],
              [(t, R / t, a * t / 2, R / t + a * t / 2) for t in np.arange(2.5, 20.01, 0.5)])
    w = W.wall()
    print({k: round(x, 3) for k, x in w.items() if isinstance(x, float)})


if __name__ == "__main__":
    main()
