r"""Chapter 64, lessons f-sigma and f-fck: scatter of strength, and the factor k from few results."""
import random
from math import sqrt

import common as c
import model as m
from common import Report

X, C = c.MIX, c.CON
Z = m.zq(1 - C["p_frac"])


def main():
    r = Report()
    (m1, s1), (m2, s2), L = X["strong"], X["weak"], X["limit_MPa"]
    r.line("LESSON f-sigma: two mixes, share of results below a strength")
    r.table(["strength", "mean 40, sd 8", "mean 37, sd 3"], [[x, m.Phi((x - m1) / s1), m.Phi((x - m2) / s2)] for x in (25, 30, 33, 35.2, 37, 40)], [".1f", ".4f", ".4f"])
    r.kv("equal shares at", m.crossing(m1, s1, m2, s2), ".1f", "MPa")
    r.kv("5 % value", f"{m1 - Z * s1:.1f}, {m2 - Z * s2:.1f}")
    r.kv("mean needed for 5 % below 30", f"{L + Z * s1:.1f}, {L + Z * s2:.1f}")
    rnd = random.Random(X["vary_seed"])
    for f in (.10, .25, .50):
        T = c.MC["n_mc_small"]
        k = 0
        for _ in range(T):
            u = lambda x: x * (1 + rnd.uniform(-f, f))
            a, b, d, e = u(m1), u(s1), u(m2), u(s2)
            if a < d:
                a, b, d, e = d, e, a, b
            k += a - Z * b < d - Z * e
        r.kv(f"the stronger mean has the lower 5 % value, inputs by {f:.0%}", k / T, ".2f")
    r.line()
    r.line("LESSON f-fck: six results")
    x = c.WEI["strength_results_MPa"]
    n = len(x)
    xb = sum(x) / n
    s = sqrt(sum((v - xb) ** 2 for v in x) / (n - 1))
    r.kv("mean, sd", f"{xb:.3f}, {s:.3f}")
    r.line("  squares: " + ", ".join(f"{(v - xb) ** 2:.2f}" for v in x) + f"; sum {sum((v - xb) ** 2 for v in x):.2f}")
    for name, k in (("1.645", Z), ("sd known", m.k_known_sigma(.05, .95, n)), ("sd from the six", m.k_unknown_sigma(.05, .95, n))):
        r.kv(f"limit with k, {name}", f"{k:.3f}: {xb - k * s:.1f}")
    rows = [[n_, m.k_known_sigma(.05, .95, n_), m.k_unknown_sigma(.05, .95, n_), m.rate_limit_above_truth(Z, n_),
             m.rate_limit_above_truth(m.k_known_sigma(.05, .95, n_), n_)] for n_ in (3, 6, 10, 15, 30, 100)]
    r.table(["n", "k, sd known", "k, sd from n", "wrong with 1.645", "wrong with k known"], rows, ["d", ".2f", ".2f", ".3f", ".3f"])
    from scipy.stats import chi2
    r.kv("sd of six results: median, relative scatter", f"{sqrt(chi2.ppf(.5, 5) / 5):.3f}, {1 / sqrt(10):.2f}")
    r.line("sd of ten results 4.1: as far or farther to the same side, if the true sd is")
    for g in (3., 3.5, 5., 5.5):
        q = chi2.cdf(9 * (4.1 / g) ** 2, 9)
        r.kv(f"  {g}", min(q, 1 - q), ".3f")
    r.kv("steps from 1.645: mean unknown, nine times in ten", f"{Z / sqrt(6):.2f}, {m.zq(.9) / sqrt(6):.2f}")
    mult = m.required_margin_sigmas(.05, .95, .90, 6)
    r.kv("mean above 30, in sd, to pass nine times in ten (sd known, n = 6)", mult, ".3f")
    r.kv("  sd 3, 6", f"{30 + 3 * mult:.1f}, {30 + 6 * mult:.1f}")
    r.kv("  planned for sd 4, true sd 6: share below 30", f"{m.Phi(-mult):.4f}, {m.fraction_below(4 * mult, 6):.4f}")
    r.save(c.out("l_concrete"))


if __name__ == "__main__":
    main()
