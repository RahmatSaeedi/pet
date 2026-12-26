"""Plot data of the Chapter 72 figures (diagrams/data/ch72-*.csv)."""
import math

import common as c
import model as m
from homayoun.report import write_csv


def main():
    write_csv("diagrams/data/ch72-answer.csv", ["k", "s", "sum"], [[k + 1, m.share(k, 30, c.F18), m.total(k + 1, 30, c.F18)] for k in range(8)])
    write_csv("diagrams/data/ch72-owner.csv", ["a", "none", "one", "both"], [[i / 50] + [100 * x for x in m.owners(i / 50, i / 50)] for i in range(51)])
    write_csv("diagrams/data/ch72-vendor.csv", ["x", "y"], [[70 + 0.68 * i, math.exp(-0.5 * ((70 + 0.68 * i - 100) / 10) ** 2)] for i in range(101)])
    write_csv("diagrams/data/ch72-scope.csv", ["g", "p"], [[i / 2, 100 * m.conf(20 - i / 2, c.SD_GROW)] for i in range(57)])
    write_csv("diagrams/data/ch72-scope-dots.csv", ["g", "p"], [[2 * k, 100 * m.conf(20 - 2 * k, c.SD_GROW)] for k in range(0, 13)])
    write_csv("diagrams/data/ch72-copies.csv", ["k", "p"], [[k, 100 * c.CO["keep"] ** k] for k in range(0, 9)])
    write_csv("diagrams/data/ch72-wit.csv", ["n", "r0", "r2", "r5", "r1"], [[n] + [m.n_eff(n, q) for q in (0, .2, .5, 1)] for n in range(1, 13)])
    lo, hi = c.BA["low_pct"] / 100, c.BA["high_pct"] / 100
    med = math.sqrt((1 + lo) * (1 + hi))
    s8, s9 = (m.sigma_from_band(lo, hi, p) for p in (.8, .9))

    def pdf(x, s):
        return math.exp(-0.5 * (math.log(x / med) / s) ** 2) / (x * s * math.sqrt(2 * math.pi))
    write_csv("diagrams/data/ch72-band.csv", ["x", "p80", "p90"], [[50 + i, pdf((50 + i) / 100, s8), pdf((50 + i) / 100, s9)] for i in range(0, 136)])


if __name__ == "__main__":
    main()
