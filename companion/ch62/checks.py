r"""Chapter 62 checks: every verification quoted in the lessons, each with what DIFFERS between the two
routes and ONE of the four independence labels.  Writes expected/checks.txt and
expected/checks.json (unrounded).  Raw strings only.

The four labels: independent; consistency (one value from two equivalent algebras); re-run (the
same calculation by other code or in another chapter); same model, one route exact and the other an
approximation of it (a truncation, an expansion, a numerical evaluation, a sampling).
THIS CHAPTER HAS NO INDEPENDENT ROW and says so."""
import itertools
import json
import math
import os
import random

import common as c
import model as m
from homayoun.report import Report, ROOT

MAIN = __name__ == "__main__"
V, rows = {}, []
EX = "same model, exact vs approximation"


def add(key, what, a, b, differs, indep, val, unit, extra=""):
    rows.append([key, what, a, b, differs, indep, val, unit, extra])
    V[key] = val


def simpson(f, a, b, n=2000):
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3.0


# 1 critical path: the forward-backward pass against listing every path
TASKS = c.TASKS
res, L, order = m.cpm(TASKS)
pred = {t[0]: list(t[2]) for t in TASKS}
dur = {t[0]: float(t[1]) for t in TASKS}
succ = {n: [] for n in dur}
for n, ps in pred.items():
    for p in ps:
        succ[p].append(n)


def longest(n):
    if not succ[n]:
        return dur[n]
    return dur[n] + max(longest(s) for s in succ[n])


starts = [n for n in dur if not pred[n]]
L_paths = max(longest(n) for n in starts)
add("cpm", "project length", "forward and backward pass", "longest of all start-to-end paths",
    "dynamic programming against listing every path; same network", "re-run", res["install"]["EF"] - L_paths, "d")

# 2 normal distribution function: erf against numerical integration of the density
z = 1.2
add("phi", "normal distribution function Phi(1.2)", "0.5 (1 + erf(z/sqrt 2))", "Simpson integral of the density from -8 to z",
    "closed form in erf against a numerical quadrature of the same density", EX,
    m.Phi(z) - simpson(m.phi, -8.0, z), "")

# 3 expected lateness: closed form against quadrature
prom, need, sd = 70.0, 75.0, 15.0
q_num = simpson(lambda x: max(0.0, x - need) * math.exp(-0.5 * ((x - prom) / sd) ** 2) / (sd * math.sqrt(2 * math.pi)),
                prom - 10 * sd, prom + 10 * sd, 4000)
add("lateness", "expected days late, process_data", "sd (phi(z) - z (1 - Phi(z)))", "Simpson integral of (x - need)+ f(x)",
    "closed form against numerical integration of the same normal density", EX,
    m.expected_lateness(prom, need, sd) - q_num, "d")

# 4 package probability: product formula against Monte Carlo of the independent items
items = c.ITEMS
T0 = c.DL["due_days"]
rnd = random.Random(620)
nsim = 200000
hit = 0
for _ in range(nsim):
    ok = True
    for _, med, s in items:
        if med * math.exp(s * rnd.gauss(0, 1)) > T0:
            ok = False
    hit += ok
ph = hit / nsim
pc = m.p_all_independent(items, T0)
se = math.sqrt(ph * (1 - ph) / nsim)
add("pall", "P(all six in by 260 d), independent", "product of six lognormal CDFs", "Monte Carlo of the six draws",
    "closed form against sampling; the same independent model", EX, ph - pc, "", f"n {nsim}, se {se:.2e} (se of the sampled estimate)")
V["pall_se"], V["pall_n"] = se, nsim

# 5 shared-shock probability: mixture formula against the mean of the pmf (consistency) and the Monte Carlo of l_common
cc = c.CC
pj = m.p_all_common(items, T0, cc["q_shock"], cc["shock_days"])
pm = m.late_count_pmf_common(items, T0, cc["q_shock"], cc["shock_days"])
add("pmf0", "P(no item late), shared shock", "mixture of two products", "first entry of the late-count distribution",
    "two algebras for one number (a product and a convolution of Bernoulli laws)", "consistency", pj - pm[0], "")

# 6 contract optimum: closed form against a grid
CT = c.CT
C0, sig, k, rho = CT["C0"], CT["sigma"], CT["k_effort"], CT["rho_risk"]
u_cf = m.best_share(k, rho, sig)
grid = [i / 20000.0 for i in range(20001)]
u_gr = min(grid, key=lambda u: m.owner_cost(u, C0, sig, k, rho))
add("ustar", "best contractor share", "1/(1 + k rho sigma^2)", "minimum of the owner cost on a grid of step 5e-5",
    "calculus against a search; the same cost function", EX, u_cf - u_gr, "", "grid step 5e-5")

# 7 annuity: closed form against the year sum
rb = c.BD["r_base"]
ysum = sum(1.0 / (1 + rb) ** t for t in range(1, 21))
add("annuity", "present value of 20 level payments", "(1 - (1+r)^-n)/r", "twenty discounted terms added",
    "none: the closed form is the geometric-series sum of the other", "consistency", m.annuity_factor(rb, 20) - ysum, "")

# 8 break-even weight: formula against bisection on the reweighted totals
BD = c.BD
W = BD["weights"]
S = [m.score_price_ratio(BD["price"]), BD["technical"], m.score_min_better(BD["delivery_days"]), BD["record"]]
cols = list(zip(*S))
w_cf = m.crossing_weight(cols[1], cols[3], W, 0)


def dQS(w0):
    V_ = m.weighted(S, m.reweight(W, 0, w0))
    return V_[1] - V_[3]


w_bi = m.solve_bisect(dQS, 0.2, 0.6)
add("crossw", "price weight at which Q and S tie", "closed form (linearity in w)", "bisection on the reweighted scores",
    "algebra of a straight line against a numerical root of the same function", EX, w_cf - w_bi, "")

# 9 interface pairs: formula against listing
add("pairs", "pairs among 24 packages", "N(N-1)/2", "length of the list of combinations",
    "none: both count the same pairs", "consistency", float(m.pairs(24) - len(list(itertools.combinations(range(24), 2)))), "")

# 10 grouping: continuous optimum against the best integer divisor
Gs = m.best_groups_continuous(24)
add("groups", "interface count at the best group size", "continuous G* = 6.604", "best divisor of 24 (G = 6)",
    "a continuous variable against an integer one; the same count function", EX,
    m.group_interfaces(24, Gs) - m.group_interfaces(24, 6), "")

# 11 exact lot against binomial
N_, n_, c_ = 400, 65, 3
pa_h, pa_b = m.accept_prob_lot(N_, 20, n_, c_), m.accept_prob(n_, c_, 0.05)
add("hyper", "P(accept), plan (65, 3), 5 % of a lot of 400", "hypergeometric (lot of 400 with 20 defectives)",
    "binomial with p = 0.05", "sampling without replacement against with replacement; the same plan", EX,
    pa_h - pa_b, "")

# 12 zero-defect bound against 3/n and Chapter 58
add("rule3", "bound after 45 clean items", "1 - alpha^(1/n)", "3/n", "the logarithm -ln 0.05 = 2.9957 is replaced by 3",
    EX, m.upper_bound(45, 0, 0.05) - 3.0 / 45, "")
ch58 = json.load(open(os.path.join(ROOT, "companion", "ch58", "expected", "handover.json"), encoding="utf-8"))
b58 = float(ch58["test.media_fill_bound_zero_failures"]["value"])
add("ch58", "bound after 3000 clean units, Chapter 58 key", "1 - alpha^(1/n) here", "Chapter 58 test.media_fill_bound_zero_failures",
    "two programs in two chapters; the same relation", "re-run", m.upper_bound(3000, 0, 0.05) - b58, "")

# 13 Clopper-Pearson upper bound: residual of the defining equation
pu = m.upper_bound(50, 2, 0.05)
add("cp", "upper bound after 2 defectives in 50", "bisection on P(X <= 2) = 0.05", "the binomial sum evaluated at the answer",
    "none: the second route evaluates the equation the first one solved", "consistency", 0.05 - m.binom_cdf(2, 50, pu), "")

# 14 spares: Poisson formula against the simulated stock (l_spares), read from valid.json
VJ = json.load(open(os.path.join(ROOT, "companion", "ch62", "expected", "valid.json"), encoding="utf-8")) \
    if os.path.exists(os.path.join(ROOT, "companion", "ch62", "expected", "valid.json")) else {}
if "sim_S2_mean" in VJ:
    add("spares", "P(shelf empty), 2 spares", "1 - Poisson cdf(S-1; mu)", "simulation of orders and deliveries",
        "formula against a simulation of the stock itself; the same demand law", EX,
        VJ["sim_S2_exact"] - VJ["sim_S2_mean"], "",
        f"n {int(VJ['sim_n_runs'])} runs x {int(VJ['sim_fail_per_run'])} failures, se {VJ['sim_S2_se']:.2e} (se of the simulated mean)")
    V["spares_se"] = VJ["sim_S2_se"]

# 15 compound Poisson: variance from the pmf against mu1 + m^2 mu_b
SR = c.SR
mu1, mub = SR["n_units"] * SR["lam_per_year"] * SR["lead_years"], SR["p_batch_per_year"] * SR["lead_years"]
pmf = m.compound_pmf(mu1, mub, SR["batch_size"], kmax=60)
mean_p = sum(k_ * p for k_, p in enumerate(pmf))
var_p = sum((k_ - mean_p) ** 2 * p for k_, p in enumerate(pmf))
add("compound", "variance of units failed in a lead time", "sum over the convolved pmf", "mu1 + m^2 mu_b",
    "none: the formula is the variance of the same compound law", "consistency",
    var_p - (mu1 + SR["batch_size"] ** 2 * mub), "")

UNITS = {r[0]: r[7] for r in rows}
rep = Report()
rep.line("Chapter 62 checks: what each pair of routes differs by")
for key, what, a, b, d, ind, val, unit, extra in rows:
    rep.line(f"{key}: {val:+.3e} {unit}  [{ind}]")
    if extra:
        rep.line(f"    {extra}")
if MAIN:
    rep.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch62", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"values": V, "units": UNITS, "rows": rows}, fh, indent=1, ensure_ascii=False)
