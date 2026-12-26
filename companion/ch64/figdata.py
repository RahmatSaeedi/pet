r"""Plot data of the Chapter 64 figures (diagrams/data/ch64-*.csv)."""
from math import exp, log

import common as c
import l_record as lr
import l_weld as lw
import model as m
from homayoun.report import write_csv


def csv(name):
    return f"diagrams/data/ch64-{name}.csv"


def main():
    pu = m.zero_fail_bound(20, .95)
    write_csv(csv("rule"), ["p", "wrong", "good"], [[k / 2, 100 * (1 - k / 200) ** 20 if k / 200 > pu else 0, 100 * (1 - k / 200) ** 20] for k in range(0, 101)])
    write_csv(csv("count"), ["M", "n20", "n40", "n60"], [[M] + [100 * m.hyper_p_none(120, M, n) for n in (20, 40, 60)] for M in range(0, 23)])
    P = lambda x, A, s: m.Phi((A - x) / s) - m.Phi((-A - x) / s)
    write_csv(csv("read"), ["x", "exact", "plain", "guard"], [[x / 20, 1 if x < 60 else 0, P(x / 20, 3., .6), P(x / 20, 2.4, .6)] for x in range(0, 101)])
    write_csv(csv("pod"), ["a", "one", "two"], [[a / 20, m.pod_lognormal(a / 20, 2., .35), m.pod_lognormal(a / 20, 2.5, .4)] for a in range(1, 121)])
    write_csv(csv("second"), ["rho", "same", "other", "indep"], [[q / 40, *(lambda v: (v[2], v[3], v[1]))(lw.second(q / 40))] for q in [*range(0, 40), 39.4, 39.8, 39.95, 40]])
    (m1, s1), (m2, s2) = c.MIX["strong"], c.MIX["weak"]
    d = lambda x, a, s: m.normal_pdf(x, a, s)
    write_csv(csv("strength"), ["x", "strong", "weak"], [[x / 2, d(x / 2, m1, s1), d(x / 2, m2, s2)] for x in range(20, 141)])
    write_csv(csv("k"), ["n", "known", "unknown"], [[n, m.k_known_sigma(.05, .95, n), m.k_unknown_sigma(.05, .95, n)] for n in range(3, 41)])
    write_csv(csv("pchart"), ["t", "x"], [[t, x] for t, x in lr.series()])


if __name__ == "__main__":
    main()
