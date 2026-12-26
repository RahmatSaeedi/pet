r"""Lessons f-qual, f-oc and f-plan: what an audit tells you, the operating-characteristic curve of a
lot-sampling plan, and what "zero defects in n" bounds (A-1230, A-1231).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch62/l_supplier.py"""
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
QL, SP = c.QL, c.SP
pi, s, f = QL["pi_bad"], QL["s_reject_bad"], QL["f_reject_good"]
F, G, ca = QL["F_failure"], QL["G_fallback_premium"], QL["audit_cost"]

# ---------------------------------------------------------------------- f-qual
r = Report()
r.line("What an audit tells you (A-1230)")
r.kv("prior share of unsuitable suppliers pi", pi, ".2f")
r.kv("audit rejects an unsuitable one (s)", s, ".2f")
r.kv("audit rejects a suitable one (f)", f, ".2f")
r.line()
# [start: bayes]
p_pass_bad = pi * (1 - s)                 # unsuitable and passed
p_pass_good = (1 - pi) * (1 - f)          # suitable and passed
post_bad = p_pass_bad / (p_pass_bad + p_pass_good)
# [end: bayes]
r.kv("P(unsuitable and passes)", p_pass_bad, ".4f")
r.kv("P(suitable and passes)", p_pass_good, ".4f")
r.kv("P(passes)", p_pass_bad + p_pass_good, ".4f")
r.kv("P(unsuitable | passed)", post_bad, ".4f")
r.kv("fall from the prior", pi - post_bad, ".4f")
p_rej_bad = pi * s
p_rej_good = (1 - pi) * f
r.kv("P(rejected)", p_rej_bad + p_rej_good, ".4f")
r.kv("P(suitable | rejected)", p_rej_good / (p_rej_bad + p_rej_good), ".4f")
r.line()
rows = []
for p0 in QL["pi_grid"]:
    rows.append([p0, m.p_pass(p0, s, f), m.posterior_bad_given_pass(p0, s, f),
                 p0 * s / (p0 * s + (1 - p0) * f)])
r.line("The posterior depends on the prior")
r.table(["prior pi", "P(pass)", "P(bad|pass)", "P(bad|reject)"], rows, [".2f", ".4f", ".4f", ".4f"])
r.line()
r.line("The same audit repeated k times, each assumed independent of the others")
rows = []
for k in (1, 2, 3, 4):
    a = pi * (1 - s) ** k
    b = (1 - pi) * (1 - f) ** k
    rows.append([k, a / (a + b), a + b])
r.table(["k audits", "P(bad|all pass)", "P(all pass)"], rows, [".0f", ".4f", ".4f"])
r.line()
r.line("A blind spot: a share b of unsuitable suppliers is invisible to the audit")
rows = []
for bb in (0.0, 0.25, 0.5, 0.75):
    s_eff = s * (1 - bb)
    rows.append([bb, s_eff, m.posterior_bad_given_pass(pi, s_eff, f)])
r.table(["blind b", "effective s", "P(bad|pass)"], rows, [".2f", ".4f", ".4f"])
r.line("  with b = 0.5, repeated audits stop helping beyond the visible share:")
bb = 0.5
rows = []
for k in (1, 2, 4, 8):
    seen_pass = (1 - bb) * (1 - s) ** k + bb          # blind ones always pass
    a = pi * seen_pass
    b2 = (1 - pi) * (1 - f) ** k
    rows.append([k, a / (a + b2)])
r.table(["k audits", "P(bad|all pass), b=0.5"], rows, [".0f", ".4f"])
r.line()
r.line("Is the audit worth its cost? (cu: failure F, fallback premium G, audit c)")
r.kv("failure cost F", F, ".1f")
r.kv("premium of the known-good fallback G", G, ".1f")
r.kv("audit cost c", ca, ".1f")
no_audit = pi * F
with_audit = m.expected_cost_audit(pi, s, f, F, G, ca)
r.kv("expected cost, accept blindly", no_audit, ".4f")
r.kv("expected cost, audit then accept the passed", with_audit, ".4f")
r.kv("break-even audit cost c*", m.audit_breakeven_cost(pi, s, f, F, G), ".4f")
r.line()
rows = []
for p0 in QL["pi_grid"]:
    rows.append([p0, p0 * F, m.expected_cost_audit(p0, s, f, F, G, ca), m.audit_breakeven_cost(p0, s, f, F, G)])
r.table(["prior pi", "blind cost", "audit cost", "break-even c*"], rows, [".2f", ".3f", ".3f", ".3f"])
if MAIN:
    r.save(c.out("l_qual"))
c.publish(post_bad=post_bad, audit_breakeven=m.audit_breakeven_cost(pi, s, f, F, G),
          no_audit=no_audit, with_audit=with_audit)

# ---------------------------------------------------------------------- f-oc
r = Report()
N = SP["N_lot"]
r.line("Operating-characteristic curves of lot plans (n, c), lot size N = %d (A-1231)" % N)
r.line("Accept the lot when at most c of the n sampled items are defective")
# [start: oc]
def pa_binomial(n, c_, p):
    return sum(math.comb(n, k) * p ** k * (1 - p) ** (n - k)
               for k in range(c_ + 1))
# [end: oc]
plans = [tuple(x) for x in SP["plans"]]
designed = m.find_plan(SP["p1"], SP["alpha"], SP["p2"], SP["beta"])
allp = plans + [designed]
hdr = ["p"] + [f"({n},{cc})" for n, cc in allp]
rows = []
for p in SP["p_grid"]:
    rows.append([p] + [pa_binomial(n, cc, p) for n, cc in allp])
r.table(hdr, rows, [".3f"] + [".4f"] * len(allp))
r.line()
r.line("Producer's risk alpha = 1 - Pa(p1) and consumer's risk beta = Pa(p2)")
r.kv("p1 (a good lot), p2 (a bad lot)", f"{SP['p1']}, {SP['p2']}")
rows = []
for n, cc in allp:
    rows.append([f"({n},{cc})", 1 - pa_binomial(n, cc, SP["p1"]), pa_binomial(n, cc, SP["p2"])])
r.table(["plan", "alpha", "beta"], rows, ["", ".4f", ".4f"])
r.line()
r.kv("design target: alpha at most", SP["alpha"], ".2f")
r.kv("design target: beta at most", SP["beta"], ".2f")
r.kv("smallest plan found (n, c)", f"({designed[0]}, {designed[1]})")
r.kv("its alpha", 1 - pa_binomial(*designed, SP["p1"]), ".4f")
r.kv("its beta", pa_binomial(*designed, SP["p2"]), ".4f")
r.kv("share of the lot of 400 that it samples", designed[0] / N, ".4f")
r.line()
r.line("Exact lot (hypergeometric) against the binomial, plan %s" % (designed,))
rows = []
for p in (0.02, 0.05, 0.10, 0.20):
    D = round(p * N)
    rows.append([p, D, m.accept_prob_lot(N, D, *designed), pa_binomial(*designed, p)])
r.table(["p", "D", "Pa exact", "Pa binomial"], rows, [".2f", ".0f", ".5f", ".5f"])
r.line()
r.line("Average outgoing quality when a rejected lot is fully inspected, corrected")
rows = []
aoq_max = []
for n, cc in allp:
    best = (0.0, 0.0)
    for i in range(1, 2000):
        p = i / 4000.0
        v = m.aoq(n, cc, p, N)
        if v > best[0]:
            best = (v, p)
    aoq_max.append(best)
    rows.append([f"({n},{cc})", best[0], best[1]])
r.table(["plan", "AOQL", "at p"], rows, ["", ".5f", ".4f"])
if MAIN:
    r.save(c.out("l_oc"))
c.publish(plan_n=designed[0], plan_c=designed[1],
          plan_alpha=1 - pa_binomial(*designed, SP["p1"]), plan_beta=pa_binomial(*designed, SP["p2"]),
          aoql_designed=aoq_max[-1][0])

# ---------------------------------------------------------------------- f-plan
r = Report()
al = SP["alpha"]
r.line("What does 'zero defects in n' bound? (A-1231)")
r.line("Chapter 58: p_up = 1 - alpha^(1/n), which is about 3/n at alpha = 0.05")
rows = []
for n in SP["n_zero"]:
    pu = 1 - al ** (1 / n)
    Dmax = m.max_defectives_zero_found(N, n, al) if n < N else None
    rows.append([n, pu, 3.0 / n, 100 * (3.0 / n - pu) / pu, Dmax if Dmax is not None else -1, pu * N])
r.table(["n", "p_up", "3/n", "3/n high %", "D max", "p_up N"], rows,
        [".0f", ".5f", ".5f", ".2f", ".0f", ".2f"])
r.line("  D max: largest defective count in a lot of 400 with P(zero found) >= 0.05")
r.line()
r.line("Probability of passing a zero-defect plan at the bound itself (binomial)")
for n in (22, 45, 90):
    pu = 1 - al ** (1 / n)
    r.kv(f"n = {n}: Pa at p_up", (1 - pu) ** n, ".6f")
r.line()
# [start: cp]
def p_upper(n, c_, alpha):
    """Largest p with P(X <= c_) >= alpha, found by bisection."""
    return m.upper_bound(n, c_, alpha)
# [end: cp]
r.line("Upper bound after c defectives in n = 50 items, alpha = 0.05 (one-sided)")
rows = []
for cc in range(0, 5):
    pu = p_upper(50, cc, al)
    rows.append([cc, cc / 50, pu, pu * 50, pu * N])
r.table(["c found", "c/n", "p_up", "p_up n", "p_up N"], rows, [".0f", ".4f", ".5f", ".3f", ".2f"])
r.line()
r.line("Defects that cluster in the lot (beta-binomial, intra-lot correlation icc)")
r.line("Pa of plan (32, 1) at the SAME mean defect rate p")
rows = []
for p in (0.02, 0.05, 0.10):
    row = [p]
    for icc in SP["icc_grid"]:
        if icc == 0.0:
            row.append(m.accept_prob(32, 1, p))
        else:
            a, b = m.beta_params(p, icc)
            row.append(m.betabinom_cdf(1, 32, a, b))
    rows.append(row)
r.table(["p"] + [f"icc {x:.2f}" for x in SP["icc_grid"]], rows, [".2f"] + [".4f"] * len(SP["icc_grid"]))
r.line()
r.line("P(zero defects seen in n = 45) at mean rate p, clustered lots")
rows = []
for p in (0.02, 0.05, 0.065):
    row = [p]
    for icc in SP["icc_grid"]:
        if icc == 0.0:
            row.append(m.accept_prob(45, 0, p))
        else:
            a, b = m.beta_params(p, icc)
            row.append(m.betabinom_cdf(0, 45, a, b))
    rows.append(row)
r.table(["p"] + [f"icc {x:.2f}" for x in SP["icc_grid"]], rows, [".3f"] + [".4f"] * len(SP["icc_grid"]))
if MAIN:
    r.save(c.out("l_plan"))
a, b = m.beta_params(0.05, 0.20)
c.publish(zero45_bound=1 - al ** (1 / 45), zero45_three_over_n=3 / 45,
          bb_zero45_p05_icc20=m.betabinom_cdf(0, 45, a, b), bin_zero45_p05=m.accept_prob(45, 0, 0.05))
