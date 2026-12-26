r"""Chapter 66 checks: every verification quoted in the lessons, each with what DIFFERS between the two routes
and ONE of the four independence labels.  Writes expected/checks.txt and expected/checks.json (unrounded).
Sampling rows carry the standard error of the compared estimator and the sample count.  Raw strings only.

The four labels: independent; consistency (one value from two equivalent algebras); re-run (the same
calculation by other code or in another chapter); same model, one route exact and the other an
approximation of it (a truncation, an expansion, a numerical evaluation, a sampling).
THIS CHAPTER HAS NO INDEPENDENT ROW and says so.

Two kinds of row are deliberately ABSENT and are cited in _66-v-tools.qmd instead of printed again:
the failure-finding interval, whose value is read from Chapter 38's published key, and the two
capture-recapture rows, which Chapter 41 already publishes at the same cv grid and trial count."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import Report, ROOT

MAIN = __name__ == "__main__"
V, rows = {}, []
EX = "same model, exact vs approximation"
J = json.load(open(os.path.join(ROOT, "companion", "ch66", "expected", "valid.json"), encoding="utf-8"))


def add(key, what, a, b, differs, indep, val, unit, extra=""):
    rows.append([key, what, a, b, differs, indep, val, unit, extra])
    V[key] = val


def simpson(f, a, b, n=4000):
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3.0


# 1 age replacement: the optimiser against the stationarity condition solved by bisection
eta, k, cf = c.BATH["weibull_eta_h"], c.BATH["weibull_k"], c.POL["cost_ratio"]
a_, b_ = 0.05 * eta, 3.0 * eta
for _ in range(200):
    mid = 0.5 * (a_ + b_)
    if m.optimum_condition(a_, eta, k, cf) * m.optimum_condition(mid, eta, k, cf) <= 0:
        b_ = mid
    else:
        a_ = mid
T_root = 0.5 * (a_ + b_)
T_opt, _ = m.age_opt(eta, k, cf)
add("tstar", "best replacement age, h", "grid search then golden section on the cost rate",
    "bisection on h(T) int R - F(T) = 1/(cf-1)", "a search over the cost against a root of its derivative; the same model",
    EX, T_opt - T_root, "h")

# 2 mean cycle length: Simpson against the closed form at k = 1
Tt = 5000.0
cl = 10000.0 * (1 - math.exp(-Tt / 10000.0))
add("cyclelen", "integral of R(t) for k = 1", "Simpson, 4000 steps", "eta (1 - exp(-T/eta))",
    "numerical quadrature against the exponential's closed form", EX, m.mean_cycle_len(Tt, 10000.0, 1.0) - cl, "h")

# 3 inherent availability: this chapter against Chapter 38
add("avail", "inherent availability, MTBF 40 d, MTTR 1.2 d", "MTBF/(MTBF + MTTR) in this chapter",
    "Chapter 38 avail_ss", "two functions in two chapters; the same relation", "re-run",
    m.a_inherent(c.CY_MTBF, c.CY_MTTR[1]) - c.m38.avail_ss(c.CY_MTBF, c.CY_MTTR[1]), "")

# 4 chain: 16-state steady state against the product of the four availabilities, as many crews as units
Ls = [1 / x for x in (60.0, c.CY_MTBF, 30.0, 20.0)]
Ms = [1 / x for x in (2.5, c.CY_MTTR[1], 0.5, 0.2)]
pi4 = m.steady(m.chain_generator(Ls, Ms, 4, [0, 1, 2, 3]))
prod = math.prod(m.a_inherent(a, b) for a, b in zip((60.0, c.CY_MTBF, 30.0, 20.0), (2.5, c.CY_MTTR[1], 0.5, 0.2)))
add("chain4", "all four units up, four crews", "linear solve of the 16-state generator", "product of the four availabilities",
    "a joint-state balance against independent units; they must agree only when no unit waits for a crew",
    "consistency", m.avail_of(pi4, [0, 1, 2, 3]) - prod, "")

# 5 chain with one crew: linear solve against the event simulation
add("chainsim", "FDG line available, one crew", "16-state linear solve", "event simulation, 20 batches of 40000 d",
    "exact stationary law against a sampled path of the same chain", EX,
    J["chain_fdg_1"] - J["chain_sim_fdg"], "",
    f"n 20 batches x 40000 d, se {J['chain_sim_fdg_se']:.2e} (se of the simulated mean)")
V["chainsim_se"] = J["chain_sim_fdg_se"]

# (the failure-finding interval is no longer a row: the value is READ from Chapter 38's published key
#  standby.test_interval_opt_h, so there is nothing left for a second route to check.)

# 6 first passage mean: formula against the sampled paths
add("fptmean", "mean time to reach the failure level, d", "D / nu", "mean of 20000 simulated paths",
    "a formula against sampled paths of the same random walk; the walk is observed on a grid and the barrier is lowered by "
    "0.5826 sigma sqrt(dt)", EX, J["cm_fpt_mean"] - J["cm_sim_mean"], "d",
    f"n {int(J['cm_n'])} paths, se {J['cm_sim_se']:.2e} (se of the sample mean)")
V["fptmean_se"] = J["cm_sim_se"]

# 7 first passage sd: formula against the sampled sd, with the kurtosis form of its standard error
sd_f = math.sqrt(J["cm_fpt_var"])
add("fptsd", "sd of the time to reach the failure level, d", "sqrt(D sigma^2 / nu^3)", "sample sd of 20000 paths",
    "a delta-method formula against a sample estimate; se uses the excess kurtosis", EX, sd_f - J["cm_sim_sd"], "d",
    f"n {int(J['cm_n'])} paths, se {J['cm_sim_sd_se']:.2e} (se of the sample sd, kurtosis form)")
V["fptsd_se"] = J["cm_sim_sd_se"]

# 8 spares: this chapter's count against Chapter 62's published key
add("s62", "spares for the single item, target 0.95", "smallest S with P(K < S) >= 0.95 here",
    "Chapter 62 spares.count_for_target", "two programs in two chapters; the same convention", "re-run",
    J["sp_S62"] - J["sp_ch62_key"], "")

# 9 Palm: simulated stock with a lognormal turnaround against the Poisson formula
add("palm", "P(shelf empty), 2 spares, lognormal turnaround", "Poisson formula with the mean turnaround",
    "simulation of orders with a lognormal turnaround", "a formula that uses only the mean against a simulation that uses the whole law",
    EX, J["sp_palm_S2_exact"] - J["sp_palm_S2_logn"], "",
    f"n 400 runs x 2000 failures, se {J['sp_palm_S2_logn_se']:.2e} (se of the lognormal estimator)")
V["palm_se"] = J["sp_palm_S2_logn_se"]

# 10 stockout wait: exact integral against the repeated simulation
add("wait", "mean wait for a part, 2 spares, d", "integral of P(Poisson(d x) >= S) over the lead time",
    "five seeds of one million demands", "a closed integral against sampled deliveries of the same demand law",
    EX, J["sp_wait_S2"] - J["sp_wait_S2_rep"], "d",
    f"n 5 seeds x 1e6 demands, se {J['sp_wait_S2_rep_se']:.2e} (se of the mean of five)")
V["wait_se"] = J["sp_wait_S2_rep_se"]

# (the two capture-recapture rows are no longer rows of THIS chapter: Chapter 41 already publishes the
#  Chapman-against-truth row and the heterogeneity row at the same cv grid and the same 20000 trials, so
#  _66-v-tools.qmd cites them instead of printing a second copy.  The chapter still runs the simulation at
#  its own counts, and the lesson says it is a re-run of Chapter 41's measurement, not a second one.)
V["chapman_se"] = J["comp_het0_se"]
V["chapmanh_se"] = J["comp_het1_se"]

# 11 chi-square coverage: NOT a check (nominal minimum against the true share), so no row; the value is kept
V["cover"] = 0.90 - J["data_cov"]
_ = ("cover", "coverage of the 90 % upper bound", "nominal 0.90", "fraction of 20000 simulated records whose bound covers the true rate",
    "a guaranteed minimum against its sampled value; the bound is conservative for a count", EX, 0.90 - J["data_cov"], "",
    f"n 20000 records, se {J['data_cov_se']:.2e} (se of the coverage)")
V["cover_se"] = J["data_cov_se"]

# 12 regression life estimate: NOT a check (the ratio is biased), so no row; the value is kept
V["proglife"] = J["prog_true_life"] - J["prog_mean_est"]
_ = ("proglife", "mean estimated life, years", "true life (w0 - wmin)/rate", "mean of 20000 simulated programmes",
    "the truth against a ratio of two sampled lines; the ratio is biased upward", EX,
    J["prog_true_life"] - J["prog_mean_est"], "a",
    f"n 20000 programmes, se {J['prog_mean_est_se']:.2e} (se of the mean estimate)")
V["proglife_se"] = J["prog_mean_est_se"]

# 13 supply weeks: product formula against the simulated years
add("weeks", "weeks without supply per year, any placement", "W P(reactor down) q_partner", "simulation, 40000 years",
    "a product formula against sampled years; the formula treats the weeks as independent", EX,
    J["sched_weeks_ind"] - J["sched_weeks_any"], "wk", f"n {int(J['sched_years'])} years, se {J['sched_weeks_any_se']:.2e} (se of the mean)")
V["weeks_se"] = J["sched_weeks_any_se"]

# 14 EBO: this chapter's truncated sum against the same series summed with Chapter 62's pmf and a longer tail
mu = 1.08
S0 = 3
TOP = 80
ebo_direct = sum((kk - S0) * c.m62.pois_pmf(kk, mu) for kk in range(S0 + 1, TOP))
top66 = int(mu + 12 * math.sqrt(mu) + 30)
add("ebo", "expected shortage with 3 spares, mu 1.08", "sum_{k>S} (k - S) P(K = k), this chapter's model",
    f"the same series with Chapter 62's pois_pmf and a longer tail",
    f"only the truncation point: this chapter stops at k = {top66}, the second route at k = {TOP}; the Poisson term "
    f"and the loop are the same algebra in two chapters, so a zero residual says the tail beyond k = {top66} "
    f"contributes nothing at double precision, and says nothing about the series itself",
    "re-run", m.ebo(S0, mu) - ebo_direct, "")

UNITS = {r[0]: r[7] for r in rows}
rep = Report()
rep.line("Chapter 66 checks: what each pair of routes differs by")
for key, what, a, b, d, ind, val, unit, extra in rows:
    rep.line(f"{key}: {val:+.3e} {unit}  [{ind}]")
    if extra:
        rep.line(f"    {extra}")
if MAIN:
    rep.save(c.out("checks"))
    with open(os.path.join(ROOT, "companion", "ch66", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"values": V, "units": UNITS, "rows": rows}, fh, indent=1, ensure_ascii=False)
