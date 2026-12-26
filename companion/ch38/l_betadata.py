"""Lesson i-beta: the common-cause share from counted events. Prior and counts
of INL/EXT-21-62940 Rev. 1 (A-751); the update is one addition."""
import common as c
import model as m
from homayoun.report import Report

D = c.data.reg("psa.inl_ccf2020")
A0, B0 = D["prior_a"], D["prior_b"]


def post(ind, com):
    return A0 + com, B0 + ind


def to_beta(alpha2):
    """Share of EVENTS that hit both -> share of ONE component's failures:
    n2/(n1/2 + n2) with alpha2 = n2/(n1 + n2)."""
    return 2 * alpha2 / (1 + alpha2)


def to_alpha2(beta):
    return beta / (2 - beta)


def row(name, a, b):
    """The formula for U takes beta, never alpha2."""
    mean = a / (a + b)
    return [name, a, b, mean, m.beta_ppf(0.05, a, b), m.beta_ppf(0.95, a, b), to_beta(mean),
            m.beta_parallel(0.01, 2, to_beta(mean))]


def table():
    t = [row("prior", A0, B0)]
    for k in ("trip_breaker", "diesel_start"):
        t.append(row(k, *post(D[k]["independent"], D[k]["common"])))
    g = D["generic_demand"]
    t.append(row("generic_demand", g["a"], g["b"]))
    return t


def main():
    r = Report()
    r.table(["record", "a", "b", "mean", "5 %", "95 %", "beta", "U(beta)"], table(),
            ["s", ".3f", ".1f", ".4f", ".5f", ".4f", ".4f", ".3e"])
    r.kv("raw share, diesel 1/(153.4+1)", 1 / 154.4, ".5f")
    r.kv("weight of common events in generic_demand", D["generic_demand"]["a"] - A0, ".2f")
    r.kv("column U: pair with u = 0.01; at beta 0.10", m.beta_parallel(0.01, 2, 0.10), ".3e")
    r.kv("alpha2 that corresponds to beta 0.10", to_alpha2(0.10), ".4f")
    r.kv("independent product", 1e-4, ".1e")
    r.save(c.out("l_betadata"))


if __name__ == "__main__":
    main()
