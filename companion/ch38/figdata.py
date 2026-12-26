"""Plot data of the Chapter 38 figures (diagrams/data/ch38-*.csv), from the
chapter's own model and register. (reliab, bathtub, optimum, hep and total
are written by their lesson programs.)"""
import math
import numpy as np
from scipy import stats
import common as c
import model as m
from homayoun.report import write_csv
import l_betadata as lb
import l_twotrain as lt
from we8 import freqs

D = "diagrams/data/ch38-"


def main():
    t = np.linspace(0, 2, 241)
    x = lt.LAM * lt.T
    a, b = 1e2 * x * (t % 1.0), 1e2 * x * ((t + 0.5) % 1.0)
    write_csv(D + "twotrain.csv", ["t", "a", "b"], [list(v) for v in zip(t, a, b)])
    u = np.logspace(-4, -1, 31)
    write_csv(D + "slope.csv", ["u", "one", "b0", "b02", "b10"],
              [[v, v, v * v, m.beta_parallel(v, 2, 0.02), m.beta_parallel(v, 2, 0.10)] for v in u])
    p0 = c.small_p()
    mcs = m.mocus(c.SMALL_TREE, "TOP")
    rows = []
    for s in np.logspace(0, 2.3, 24):
        p = {k: min(v * s, 1.0) for k, v in p0.items()}
        ex = m.exact_mcs(mcs, p)
        rows.append([ex, 100 * (m.rare_event(mcs, p) / ex - 1), 100 * (m.mcub(mcs, p) / ex - 1)])
    write_csv(D + "rare.csv", ["p", "sum", "ub"], rows)
    ft = np.linspace(0, 3, 61)
    write_csv(D + "poisson.csv", ["x", "p", "lin"], [[v, 1 - math.exp(-v), v] for v in ft])
    pp = np.logspace(-5, -1.7, 67)
    write_csv(D + "zero.csv", ["p", "n380", "n2485"], [[v, (1 - v) ** 380, (1 - v) ** 2485] for v in pp])
    B = c.BAYES
    a0, b0 = B["prior_alpha"], B["prior_alpha"] / B["prior_mean_per_h"]
    a1, b1 = m.gamma_update(a0, b0, B["failures"], B["hours"])
    a2, b2 = m.gamma_update(a1, b1, B["failures2"], B["hours2"])
    lam = np.linspace(0, 1.2e-4, 121)
    pdf = lambda a, b: stats.gamma.pdf(lam, a, scale=1 / b) * 1e-5
    write_csv(D + "bayes.csv", ["lam", "prior", "one", "two"],
              [list(v) for v in zip(lam * 1e5, pdf(a0, b0), pdf(a1, b1), pdf(a2, b2))])
    write_csv(D + "beta.csv", ["y", "mean", "lo", "hi"],
              [[4 - i, 100 * r[3], 100 * r[4], 100 * r[5]] for i, r in enumerate(lb.table())])
    # flat prior, no failure in 2485 demands: probability (percent) of each step of width w
    n, w = 2485, 2.0e-4
    S = lambda p: (1 - p) ** (n + 1)            # posterior probability of "larger than p"
    write_csv(D + "steps.csv", ["p", "pct"], [[1e3 * w * i, 100 * (S(w * i) - S(w * (i + 1)))] for i in range(11)])
    write_csv(D + "steps-line.csv", ["p", "pct"],
              [[1e3 * v, 100 * w * (n + 1) * (1 - v) ** n] for v in np.linspace(0, 2.0e-3, 81)])
    base, imp = m.importance(mcs, p0)
    write_csv(D + "import.csv", ["fv", "raw"], [[imp[e]["FV"], imp[e]["RAW"]] for e in ("CCF", "ELEC", "PA", "VA")])
    f0 = freqs()[1]
    lh0 = freqs()[0]
    ut, lh = [], []
    for i, (k, lo, hi) in enumerate((("beta", 0.02, 0.2), ("ie_scale", 1 / 3, 3.0), ("hep_scale", 0.2, 5.0))):
        A, Bb = freqs(**{k: lo}), freqs(**{k: hi})
        ut.append([3 - i, A[1] / f0, Bb[1] / f0])
        lh.append([3 - i, A[0] / lh0, Bb[0] / lh0])
    write_csv(D + "tornado-ut.csv", ["y", "lo", "hi"], ut)
    write_csv(D + "tornado-lh.csv", ["y", "lo", "hi"], lh)
    print("tornado UT", ut, "LH", lh)


if __name__ == "__main__":
    main()
