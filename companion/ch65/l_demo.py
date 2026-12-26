r"""Lessons d-demo and h-launch: runs of clean batches, the exact bound, Bayes, and the ramp (A-1284, A-1294).
Chapter 64's exact binomial bound is LOADED, not rebuilt.  Raw strings only."""
import math

import common as c
import model as m
from common import Rep as Report

DM, RP, MC = c.DM, c.RP, c.MC
MAIN = __name__ == "__main__"


# [start: run]
def expected_batches(p_fail, n):
    """E[batches until n clean in a row] = (1 - s^n) / (p s^n)."""
    s = 1.0 - p_fail
    return (1.0 - s ** n) / (p_fail * s ** n)
# [end: run]


def demo():
    r = Report()
    conf, n = DM["conf"], DM["run_length"]
    r.line("what a run of clean batches shows (A-1284)")
    r.line()
    rows = []
    for p in DM["p_fail_scan"]:
        rows.append([p, m.p_pass_run(p, n), expected_batches(p, n),
                     m.expected_batches_markov(p, n)])
    r.table(["p_fail", "P(3 clean)", "E[batches]", "E markov"], rows,
            ["", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("exact 95 % bound after 3 clean batches", m.cp_upper(0, n, conf),
         ".4f")
    r.kv("same, closed form 1 - 0.05^(1/3)", m.zero_fail_bound(n, conf), ".4f")
    for b in DM["bounds"]:
        r.kv(f"clean batches to bound failure fraction by {b}",
             m.n_for_bound(b, conf, 0))
    r.line()
    pg = m.posterior_good(DM["prior_good"], DM["p_fail_good"],
                          DM["p_fail_poor"], n)
    r.kv("prior P(good process)", DM["prior_good"], ".2f")
    r.kv("posterior P(good) after 3 clean", pg, ".4f")
    mean_p = pg * DM["p_fail_good"] + (1 - pg) * DM["p_fail_poor"]
    r.kv("posterior mean failure probability of the next batch", mean_p, ".4f")
    r.line()
    a, b = DM["beta_prior"]
    r.line(f"Beta({a:.0f}, {b:.0f}) prior from development batches")
    rows = []
    for k in (0, 3, 10, 29):
        post = m.beta_posterior_mean(a, b, 0, k)
        up = 1.0 - (1.0 - conf) ** (1.0 / (b + k))
        rows.append([k, post, up])
    r.table(["clean n", "post. mean", "95 % upper"], rows, ["d", ".4f", ".4f"])
    r.line()
    r.line("run lengths for p_fail = 0.10")
    rows = []
    for L in range(1, 8):
        rows.append([L, m.p_pass_run(0.10, L), expected_batches(0.10, L)])
    r.table(["run L", "P(L clean)", "E[batches]"], rows, ["d", ".4f", ".3f"])
    r.line()
    tr = MC["n"]
    mc, se = m.run_mc(0.10, n, tr, MC["seed"])
    r.kv("simulated E[batches], p=0.10, run 3", mc, ".3f")
    r.kv("trials", tr)
    r.kv("standard error of that mean", se, ".3f")
    r.kv("closed form", expected_batches(0.10, n), ".3f")
    if MAIN:
        r.save(c.out("l_demo"))


def ramp():
    r = Report()
    conf, bpw = RP["conf"], RP["batches_per_week"]
    r.line("ramp: clean batches and weeks to certify each stage (A-1294)")
    rows = []
    cum = 0
    for fa, b in zip(RP["stages_fa"], RP["stage_bounds"]):
        n = m.n_for_bound(b, conf, 0)
        rows.append([b, n, n / bpw])
    r.table(["bound", "clean batches", "weeks at rate"], rows,
            ["", "d", ".1f"])
    r.line()
    r.line("each stage counted from zero, and cumulatively (the clean batches of")
    r.line("an earlier stage are reused for the later bound)")
    ns = [m.n_for_bound(b, conf, 0) for b in RP["stage_bounds"]]
    r.kv("cumulative batches at the last stage", max(ns))
    r.kv("weeks if stages restart from zero", sum(ns) / bpw, ".1f", "weeks")
    r.kv("weeks if clean batches carry over", max(ns) / bpw, ".1f", "weeks")
    r.line()
    r.line("one failure inside the run costs batches (one defect allowed)")
    rows = []
    for b in RP["stage_bounds"]:
        rows.append([b, m.n_for_bound(b, conf, 0), m.n_for_bound(b, conf, 1),
                     m.n_for_bound(b, conf, 2)])
    r.table(["bound", "0 failures", "<= 1", "<= 2"], rows,
            ["", "d", "d", "d"])
    r.line()
    r.line("why the ratios are alike: n p_b tends to a Poisson mean mu_f")
    r.line("with P(Poisson(mu_f) <= f) = 1 - confidence; n ~ mu_f / p_b")
    mus = []
    for f in (0, 1, 2):
        lo, hi = 0.0, 50.0
        for _ in range(200):
            mid = (lo + hi) / 2
            cdf = sum(math.exp(-mid) * mid ** j / math.factorial(j) for j in range(f + 1))
            lo, hi = (mid, hi) if cdf > 1 - conf else (lo, mid)
        mus.append(lo)
    r.table(["failures f", "mu_f", "mu_f / mu_0"], [[f, mus[f], mus[f] / mus[0]] for f in range(3)],
            ["d", ".4f", ".3f"])
    rows = []
    for b in RP["stage_bounds"]:
        rows.append([b] + [f"{mus[f] / b:.1f} vs {m.n_for_bound(b, conf, f)}" for f in range(3)])
    r.table(["bound", "mu/b vs exact, 0", "f = 1", "f = 2"], rows, ["", "", "", ""])
    if MAIN:
        r.save(c.out("l_ramp"))


if __name__ == "__main__":
    demo()
    ramp()
