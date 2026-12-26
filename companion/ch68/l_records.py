r"""Lesson i-records: the value of knowing what the material was made of, as reduced spread of ln(Co content)."""
import math

import common as c
import l_steel
import model as m
import plan
import inventory as inv

REC = c.A("records")
LO, HI = REC["co_wppm_range_without_records"]
SIG0 = m.log_uniform_sigma(LO, HI)
SIGC = REC["co_relative_spread_with_certificate"]
SIGM = REC["measurement_relative_sd"]
P_LOSS = REC["annual_loss_probability"]


def phi(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson i-records: what the records are worth")
    r.kv("Co content range without records (A-1349)", f"{LO:g} to {HI:g}", "", "wppm")
    r.kv("sigma of ln Co, log-uniform", SIG0, ".4f")
    r.kv("sigma of ln Co with certificate", SIGC, ".3f")
    r.kv("sigma of one measurement of Co", SIGM, ".3f")
    r.line()
    rows = []
    for n in REC["sample_count_grid"]:
        s = m.posterior_sigma(SIG0, SIGM, n)
        rows.append([n, s, math.exp(1.645 * s), math.exp(1.645 * s) / math.exp(1.645 * SIG0)])
    r.table(["samples n", "sigma post", "P95/median", "vs none"], rows, [".0f", ".4f", ".3f", ".4f"])
    r.kv("no records: P95/median, normal in ln", math.exp(1.645 * SIG0), ".3f")
    r.kv("no records: P95/median, log-uniform exact", (HI / LO) ** 0.45, ".3f")
    r.kv("certificate: P95/median", math.exp(1.645 * SIGC), ".3f")
    r.kv("no records: P95/P5 spread", math.exp(2 * 1.645 * SIG0), ".1f")
    r.kv("Co-60 half-lives to absorb the no-record P95 factor", math.log2((HI / LO) ** 0.45), ".3f")
    r.kv("  = years of waiting", math.log2((HI / LO) ** 0.45) * c.half_a("Co-60"), ".2f", "a")
    r.line()
    # chance of landing on the wrong side of the D/C boundary when the median S_gamma is a factor 2 below
    t_med = l_steel.time_to("grid", plan.DEC[2] * 2.0, True)
    r.kv("deferral where median S_gamma = 2 x boundary", t_med, ".1f", "a")
    rows = []
    for lab, sg in (("none", SIG0), ("certificate", SIGC), ("n=16", m.posterior_sigma(SIG0, SIGM, 16))):
        # median S below the boundary by factor f: P(exceed) = 1 - Phi(ln f / sigma)
        for f in (2.0, 5.0):
            rows.append([lab, f, 1.0 - phi(math.log(f) / sg)])
    r.table(["records", "median below boundary x", "P(true above)"], rows, ["s", ".1f", ".4f"])
    r.line()
    rows = []
    for yrs in (10, 40, 70, 100):
        s1 = m.survival(P_LOSS, yrs)
        rows.append([yrs, s1, m.survival_copies(s1, 2), m.survival_copies(s1, 3)])
    r.table(["years kept", "one copy", "two copies", "three copies"], rows, [".0f", ".4f", ".4f", ".4f"])
    r.line("copies are taken as independent: the assumption, not a finding")
    r.line()
    s40 = m.survival(P_LOSS, 40.0)
    mix_p95 = None
    # mixture of certificate (survives) and no records (lost): P(factor > x)
    import numpy as np
    xs = np.linspace(0.5, 30.0, 6000)
    def tail(x):
        return s40 * (1 - phi(math.log(x) / SIGC)) + (1 - s40) * (1 - phi(math.log(x) / SIG0))
    mix_p95 = float(xs[np.argmax(np.array([tail(x) for x in xs]) <= 0.05)])
    r.kv("survival of one certificate over 40 a", s40, ".4f")
    r.kv("planning factor (P95 of the mixture) over 40 a", mix_p95, ".3f")
    r.kv("planning factor with the certificate surely kept", math.exp(1.645 * SIGC), ".3f")
    r.kv("planning factor with no certificate", math.exp(1.645 * SIG0), ".3f")
    c.save(r, "l_records")
