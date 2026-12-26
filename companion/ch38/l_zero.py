"""Lesson i-zero: what no failure in n demands says. Published counts of
shut-off rods and diesel generators (IAEA-TECDOC-1922, A-750)."""
import math
import common as c
from scipy import stats
from homayoun.report import Report

D = c.data.reg("psa.iaea_te1922")


def upper(n, k=0, level=0.95):
    """Upper value of p for which k or fewer failures in n demands still have
    probability 1 - level (Poisson form, as the report uses)."""
    return stats.chi2.ppf(level, 2 * k + 2) / (2 * n)


def lower(n, k, level=0.95):
    return 0.0 if k == 0 else stats.chi2.ppf(1 - level, 2 * k) / (2 * n)


def binom(n, k, level=0.95):
    """Lower and upper value from the binomial law (Clopper-Pearson), the form
    the report uses for the diesel rows."""
    lo = 0.0 if k == 0 else stats.beta.ppf(1 - level, k, n - k + 1)
    return lo, stats.beta.ppf(level, k + 1, n - k)


def split_tail(k1, n1, k2, n2):
    """If both records had one common probability, the chance that k2 or more
    of the k1 + k2 failures fall in the second record (exact counting: draw
    the failed demands from all demands; Fisher)."""
    k, n = k1 + k2, n1 + n2
    tot = math.comb(n, k)
    return sum(math.comb(n2, j) * math.comb(n1, k - j) for j in range(k2, k + 1)) / tot


def main():
    r = Report()
    rows = []
    for name, d in D.items():
        n, k = d["demands"], d["failures"]
        rows.append([name, n, k, k / n, math.log(2) / n if k == 0 else k / n, lower(n, k), upper(n, k)])
    r.table(["record", "demands", "failures", "k/n", "point", "5 %", "95 %"], rows,
            ["s", "d", "d", ".3e", ".3e", ".3e", ".3e"])
    r.line()
    n = 2485
    for p in (1e-4, 1e-3, 3 / n, 3e-3):
        r.kv(f"P(0 in {n}) at p = {p:.3e}", (1 - p) ** n, ".4f")
    r.kv("exact 95 % bound 1 - 0.05^(1/n)", 1 - 0.05 ** (1 / n), ".4e")
    r.kv("rule 3/n", 3 / n, ".4e")
    r.kv("demands for a bound of 1e-4", 3 / 1e-4, ".0f")
    r.kv("P(0 in 380) at p = 1e-3", (1 - 1e-3) ** 380, ".3f")
    r.line()
    r.kv("at most one failure, 95 %: m with e^-m (1+m) = 0.05", upper(1, 1), ".3f")
    r.kv("one failure or more, 5 %: m with 1 - e^-m = 0.05", lower(1, 1), ".4f")
    r.kv("0 of 2485: upper 95 %, uniform prior", stats.beta.ppf(0.95, 1, n + 1), ".3e")
    r.kv("0 of 2485: upper 95 %, Jeffreys prior", stats.beta.ppf(0.95, 0.5, n + 0.5), ".3e")
    r.line()
    a, b = D["diesel_hifar"], D["diesel_critical"]
    for lab, d in (("first diesel", a), ("second diesel", b)):
        lo, hi = binom(d["demands"], d["failures"])
        r.kv(f"{lab}, binomial 5 % / 95 %", f"{lo:.4f} / {hi:.4f}")
    k, nn = a["failures"] + b["failures"], a["demands"] + b["demands"]
    r.kv("expected failures of the second in one common record", k * b["demands"] / nn, ".3f")
    r.kv(f"P({b['failures']} or more of {k} there)",
         split_tail(a["failures"], a["demands"], b["failures"], b["demands"]), ".4f")
    r.kv("all 3 failures of rod_dhruva fall in it, not in 2485 others", (2780 / (2780 + 2485)) ** 3, ".3f")
    r.kv("diesel ratio of the two point values",
         (b["failures"] / b["demands"]) / (a["failures"] / a["demands"]), ".2f")
    r.save(c.out("l_zero"))


if __name__ == "__main__":
    main()
