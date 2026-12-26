"""The chapter's puzzle: a paired record, the manager's product, the condition
that breaks it, and the common-cause model that restores the count."""
import common as c
import model as m
from scipy import stats
from homayoun.report import Report

D = c.data.reg("psa.paired_record")
N, A, B, AB = D["demands"], D["fail_a"], D["fail_b"], D["both"]


def beta_from_record():
    """Solve beta + (1 - beta)^2 u = P(B|A)."""
    from scipy.optimize import brentq
    u, k = A / N, AB / A
    return brentq(lambda b: b + (1 - b) ** 2 * u - k, 0.0, 0.5)


def main():
    r = Report()
    u = A / N
    r.kv("P(A)", u, ".4f")
    r.kv("P(B | A) = both / A", AB / A, ".4f")
    r.kv("P(B | not A)", (B - AB) / (N - A), ".5f")
    r.kv("P(A and B), record", AB / N, ".4e")
    r.kv("A or B", A + B - AB, "d")
    r.kv("P(A or B)", (A + B - AB) / N, ".5f")
    r.kv("expected both, independent", N * u * u, ".2f")
    r.kv("P(at least 13 | mean 1.2)", stats.poisson.sf(AB - 1, N * u * u), ".2e")
    U = m.beta_parallel(u, 2, c.BETA)
    r.kv("U with beta 0.10", U, ".3e")
    r.kv("expected both with beta 0.10", N * U, ".2f")
    r.kv("  independent part", N * ((1 - c.BETA) * u) ** 2, ".2f")
    r.kv("  common part", N * c.BETA * u, ".2f")
    r.kv("beta solved from the record", beta_from_record(), ".4f")
    lo, hi = stats.chi2.ppf(0.05, 2 * AB) / 2, stats.chi2.ppf(0.95, 2 * AB + 2) / 2
    r.kv("90 % interval of the mean behind 13", f"{lo:.1f} to {hi:.1f}")
    r.kv("  as P(B|A)", f"{lo / A:.3f} to {hi / A:.3f}")
    c.publish(puzzle_record=AB, puzzle_model=N * U)
    r.save(c.out("l_puzzle"))


if __name__ == "__main__":
    main()
