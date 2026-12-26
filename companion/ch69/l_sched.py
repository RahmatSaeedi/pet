r"""Lessons s-dist, s-merge, s-crit, s-conf and s-delay: schedule risk built ON Chapter 62's 18-task chain
(A-1371, A-1372).  The network, the planned durations, the seed and the lognormal width are Chapter 62's, read
by name; this chapter adds the duration families, the correlation, the delay cost and the date to announce.
Raw strings only.  Run from the project root:  python -X utf8 companion/ch69/l_sched.py"""
import json
import math
import os
import random

import numpy as np

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
NET = m.Net(c.M62C.TASKS)
NAMES = NET.names
S62 = c.M62C.CH["dur_logsd"]
DUE = c.DLY["due_day"]
CLS, TC = c.SCH["classes"], c.SCH["task_class"]
N = int(c.SCH["mc_n"]) * 2            # 200000 histories for the families
NB = int(c.SCH["batches"])
SEED = int(c.SCH["seed"])


def durations(family, rng, n, rho=0.0):
    """n histories of the 18 durations (columns in NET.names order)."""
    cols = []
    if family == "lognormal":
        common = rng.standard_normal(n)
        for nm in NAMES:
            z = math.sqrt(rho) * common + math.sqrt(1.0 - rho) * rng.standard_normal(n)
            cols.append(NET.dur[NET.idx[nm]] * np.exp(S62 * z))
        return np.column_stack(cols)
    for nm in NAMES:
        a, mo, b = [x * NET.dur[NET.idx[nm]] for x in CLS[TC[nm]]]
        cols.append((m.sample_tri if family == "tri" else m.sample_pert)(rng, a, mo, b, n))
    return np.column_stack(cols)


def mean_dur(family, nm):
    d = NET.dur[NET.idx[nm]]
    if family == "lognormal":
        return d * math.exp(0.5 * S62 * S62)
    a, mo, b = [x * d for x in CLS[TC[nm]]]
    return m.tri_mean(a, mo, b) if family == "tri" else m.pert_mean(a, mo, b)


# ------------------------------------------------------------------ s-dist
r = Report()
r.line("Three duration families on Chapter 62's chain (A-1371)")
r.kv("planned chain length (Chapter 62, deterministic)", float(NET.lengths(NET.dur[None, :])[0][0]), ".1f", "d")
r.kv("Chapter 62 key chain.length_days", c.H62["chain.length_days"]["value"], ".1f", "d")
r.kv("tasks", len(NAMES), "d")
r.line()
r.line("One task, three families: the same planned 100 d, class 'vendor'")
a, mo, b = [x * 100.0 for x in CLS["vendor"]]
rows = [["triangular", m.tri_mean(a, mo, b), math.sqrt(m.tri_var(a, mo, b)), (m.tri_mean(a, mo, b) - mo) / mo],
        ["PERT", m.pert_mean(a, mo, b), math.sqrt(m.pert_var(a, mo, b)), (m.pert_mean(a, mo, b) - mo) / mo],
        ["lognormal s=0.25", 100.0 * math.exp(0.5 * S62 ** 2), 100.0 * math.sqrt((math.exp(S62 ** 2) - 1) * math.exp(S62 ** 2)), math.exp(0.5 * S62 ** 2) - 1]]
r.line(f"min {a:.0f}, mode {mo:.0f}, max {b:.0f} d")
r.table(["family", "mean d", "sd d", "mean/mode - 1"], rows, ["", ".3f", ".3f", ".4f"])
r.line()
fams = {}
rng = np.random.default_rng(SEED)
for fam in ("lognormal", "tri", "pert"):
    # [start: family]
    D = durations(fam, rng, N)
    L, EF = NET.lengths(D)
    # [end: family]
    fams[fam] = (D, L, EF)
rows = []
for fam, (D, L, EF) in fams.items():
    mean, se = m.mean_se(L)
    q50, s50 = m.quantile_batches(L, 0.5, NB)
    q80, s80 = m.quantile_batches(L, 0.8, NB)
    q90, s90 = m.quantile_batches(L, 0.9, NB)
    rows.append([fam, mean, se, q50, q80, s80, q90, s90, float((L <= DUE).mean())])
r.line(f"histories n = {N}; quantile standard errors from {NB} batches")
r.table(["family", "mean", "se", "P50", "P80", "se", "P90", "se", "P(<=422)"], rows,
        ["", ".2f", ".3f", ".1f", ".1f", ".2f", ".1f", ".2f", ".4f"])
r.line()
r.line("What actually decides P(on time): the plan's distance from the chain mean")
r.line("in units of the chain's OWN spread.  Both the shift and the width matter,")
r.line("and the three families disagree about which one dominates.")
# [start: ontime]
for fam in ("lognormal", "tri", "pert"):
    Lf = fams[fam][1]
    sdf = float(Lf.std(ddof=1))
    mf = float(Lf.mean())
    r.kv(f"{fam}: chain mean, chain sd", f"{mf:.2f} d, {sdf:.2f} d")
    r.kv("   plan 422 is this many chain sd below the mean", (mf - 422.0) / sdf, ".3f")
    r.kv("   mean shift over plan", 100.0 * (mf / 422.0 - 1.0), ".2f", "%")
    r.kv("   chain sd over chain mean (coefficient of variation)", sdf / mf, ".4f")
    r.kv("   P(<= 422) measured", float((Lf <= 422.0).mean()), ".4f")
    r.kv("   P(<= 422) if the chain were NORMAL with this mean and sd",
         m.Phi(-(mf - 422.0) / sdf), ".4f")
# [end: ontime]
r.line("The normal approximation is good for the lognormal chain (0.2277 against")
r.line("0.2326, within 2 %) and BAD for the two bounded families, which it")
r.line("overstates by 8.7 x (tri) and 1.5 x (pert): a sum of bounded-below tasks")
r.line("has a THINNER left tail than normal.  The approximation fails exactly")
r.line("where the answer is small, which is where a schedule promise lives.")
r.line()
r.line("Agreement with Chapter 62's own Monte Carlo (python loop, its seed and n)")
rnd = random.Random(int(c.M62C.CH["mc_seed"]))
lens = []
for _ in range(int(c.M62C.CH["mc_n"])):
    tt = [(nm, d * math.exp(S62 * rnd.gauss(0.0, 1.0)), p) for nm, d, p in c.M62C.TASKS]
    lens.append(c.M62.cpm(tt)[1])
lens = np.array(lens)
mean62, se62 = m.mean_se(lens)
r.kv("this chapter, re-run of Chapter 62's loop", mean62, ".5f", "d")
r.kv("   standard error", se62, ".4f", "d")
r.kv("Chapter 62 chain_mc_mean", c.V62["chain_mc_mean"], ".5f", "d")
r.kv("   difference", mean62 - c.V62["chain_mc_mean"], ".2e", "d")
r.kv("   history count", int(c.M62C.CH["mc_n"]), "d")
r.kv("   this chapter's lognormal, 200000 histories", fams["lognormal"][1].mean(), ".3f", "d")
r.kv("   difference in standard errors (two samples)", (fams["lognormal"][1].mean() - mean62) / math.hypot(m.mean_se(fams["lognormal"][1])[1], se62), ".2f")
if MAIN:
    r.save(c.out("l_dist"))
    c.publish(sched_mean_lognormal=fams["lognormal"][1].mean(), sched_mean_tri=fams["tri"][1].mean(), sched_mean_pert=fams["pert"][1].mean(),
              sched_rerun_mean62=mean62, sched_rerun_diff=mean62 - c.V62["chain_mc_mean"],
              sched_p_plan_lognormal=float((fams["lognormal"][1] <= DUE).mean()), sched_p_plan_pert=float((fams["pert"][1] <= DUE).mean()))

# ------------------------------------------------------------------ s-merge
r = Report()
r.line("Merge bias: mean of the longest path against longest of the means")
rows = []
for fam, (D, L, EF) in fams.items():
    Dm = np.array([[mean_dur(fam, nm) for nm in NAMES]])
    Lm = float(NET.lengths(Dm)[0][0])
    mean, se = m.mean_se(L)
    # the deterministic critical path's own sum of means (only the planned-critical tasks)
    crit_planned = NET.critical_flags(NET.dur[None, :], NET.lengths(NET.dur[None, :])[1], NET.lengths(NET.dur[None, :])[0])[0]
    Lcp = float(sum(mean_dur(fam, nm) for nm in NAMES if crit_planned[NET.idx[nm]]))
    rows.append([fam, Lcp, Lm, mean, se, mean - Lm])
r.table(["family", "planned path", "CPM of means", "MC mean", "se", "merge bias"], rows, ["", ".2f", ".2f", ".2f", ".3f", ".2f"])
r.line()
r.kv("tasks on the planned critical path", int(sum(crit_planned)), "d")
Lplan = float(NET.lengths(NET.dur[None, :])[0][0])
r.kv("planned length", Lplan, ".1f", "d")
r.line("Columns 2 and 3 are EQUAL to the last printed digit in all three rows.")
r.line("That is a result, not a coincidence: re-running CPM with every task at")
r.line("its family mean leaves the SAME path critical, so the planned critical")
r.line("path is still the critical path of the means.  Exact differences:")
# [start: samepath]
for fam, (D, L, EF) in fams.items():
    Dm = np.array([[mean_dur(fam, nm) for nm in NAMES]])
    Lm = float(NET.lengths(Dm)[0][0])
    Lcp = float(sum(mean_dur(fam, nm) for nm in NAMES if crit_planned[NET.idx[nm]]))
    r.kv(f"   {fam}: CPM of means minus planned path", Lm - Lcp, ".2e", "d")
# [end: samepath]
r.line("The 422 d plan to the simulated mean, split into its TWO causes:")
JENSEN = {"plan_d": Lplan, "families": {}}
for fam, (D, L, EF) in fams.items():
    Dm = np.array([[mean_dur(fam, nm) for nm in NAMES]])
    Lm = float(NET.lengths(Dm)[0][0])
    mean, se = m.mean_se(L)
    JENSEN["families"][fam] = {"cpm_of_means_d": Lm, "mc_mean_d": mean, "se_d": se,
                               "task_skew_d": Lm - Lplan, "merge_bias_d": mean - Lm,
                               "total_pct": 100.0 * (mean / Lplan - 1.0),
                               "merge_share": (mean - Lm) / (mean - Lplan)}
    r.line(f"{fam}: plan {Lplan:.1f} -> means {Lm:.2f} -> MC {mean:.2f} d")
    r.kv("   task skew (each task's mean over its plan)", Lm - Lplan, ".2f", "d")
    r.kv("   merge bias (max of paths over path of maxes)", mean - Lm, ".2f", "d")
    r.kv("   total over plan", 100.0 * (mean / Lplan - 1.0), ".2f", "%")
    r.kv("   merge bias share of the total gap", (mean - Lm) / (mean - Lplan), ".3f")
r.line()
r.line("Where the bias comes from in one picture: two parallel 180 d items, s = 0.25")
s_ = 0.25
ex2 = 180.0 * math.exp(0.5 * s_ ** 2) * 2.0 * m.Phi(s_ / math.sqrt(2.0))
one = 180.0 * math.exp(0.5 * s_ ** 2)
r.kv("mean of one item (exact)", one, ".3f", "d")
r.kv("mean of the later of two (exact, Chapter 62)", ex2, ".3f", "d")
r.kv("merge bias of two parallel items", ex2 - one, ".3f", "d")
rng2 = np.random.default_rng(SEED + 7)
X2 = 180.0 * np.exp(s_ * rng2.standard_normal((N, 2)))
mx = X2.max(axis=1)
mm, sm = m.mean_se(mx)
r.kv("Monte Carlo mean of the later", mm, ".3f", "d")
r.kv("   standard error", sm, ".3f", "d")
r.kv("   difference in standard errors", (mm - ex2) / sm, ".2f")
r.kv("   history count", N, "d")
r.line()
r.line("The merge as a function of the number of equal parallel paths k (s = 0.25)")
rng3 = np.random.default_rng(SEED + 8)
rows = []
for k in (1, 2, 3, 5, 10, 20):
    mxk = (180.0 * np.exp(s_ * rng3.standard_normal((N, k)))).max(axis=1)
    mn, se_ = m.mean_se(mxk)
    rows.append([k, mn, se_, mn - one])
r.table(["k", "mean of longest", "se", "bias over one"], rows, [".0f", ".2f", ".3f", ".2f"])
if MAIN:
    r.save(c.out("l_merge"))
    c.publish(merge_bias_lognormal=rows and fams["lognormal"][1].mean() - float(NET.lengths(np.array([[mean_dur("lognormal", nm) for nm in NAMES]]))[0][0]),
              merge_bias_pert=fams["pert"][1].mean() - float(NET.lengths(np.array([[mean_dur("pert", nm) for nm in NAMES]]))[0][0]),
              merge_two_exact=ex2 - one, merge_two_mc=mm - one, merge_two_se=sm)
    # the Jensen decomposition feeds a GENERATED table fragment (D-013), never a hand-typed one
    with open(os.path.join(c.HERE, "expected", "jensen.json"), "w", encoding="utf-8", newline=chr(10)) as _fh:
        json.dump(JENSEN, _fh, indent=1, sort_keys=True)
        _fh.write(chr(10))

# ------------------------------------------------------------------ s-crit
r = Report()
r.line("Criticality index and cruciality (A-1371)")
D, L, EF = fams["lognormal"]
flags = NET.critical_flags(D, EF, L)
planned = NET.critical_flags(NET.dur[None, :], NET.lengths(NET.dur[None, :])[1], NET.lengths(NET.dur[None, :])[0])[0]


def ranks(a):
    o = np.argsort(a, kind="stable")
    rk = np.empty(len(a))
    rk[o] = np.arange(len(a))
    return rk


rl = ranks(L)
rows = []
for nm in NAMES:
    i = NET.idx[nm]
    ci = float(flags[:, i].mean())
    # [start: cruciality]
    crucial = float(np.corrcoef(D[:, i], L)[0, 1])
    crucial_rank = float(np.corrcoef(ranks(D[:, i]), rl)[0, 1])
    # [end: cruciality]
    rows.append([nm, NET.dur[i], "yes" if planned[i] else "no", ci, crucial, crucial_rank])
rows.sort(key=lambda x: -x[4])
r.line(f"lognormal s = {S62}; histories n = {N}")
r.table(["task", "plan d", "planned crit.", "CI", "cruciality", "rank corr"], rows, ["", ".0f", "", ".4f", ".4f", ".4f"])
r.line()
ci_se = math.sqrt(0.25 / N)
r.kv("largest standard error of a criticality index", ci_se, ".5f")
r.kv("tasks critical in the plan", int(planned.sum()), "d")
r.kv("tasks whose CI is below 1 among those", int(sum(1 for nm in NAMES if planned[NET.idx[nm]] and flags[:, NET.idx[nm]].mean() < 0.9999)), "d")
r.kv("tasks not critical in the plan but critical in some history", int(sum(1 for nm in NAMES if (not planned[NET.idx[nm]]) and flags[:, NET.idx[nm]].mean() > 0.0)), "d")
r.kv("sum of cruciality-squared (linear share of variance)", float(sum(x[4] ** 2 for x in rows)), ".4f")
fl = flags[:, NET.idx["foundation"]].mean()
r.kv("float of the foundation path in the plan (Chapter 62)", c.H62["chain.float_days.foundation"]["value"], ".1f", "d")
r.kv("   criticality index of foundation", float(fl), ".4f")
r.kv("   criticality index of excavate", float(flags[:, NET.idx["excavate"]].mean()), ".4f")
if MAIN:
    r.save(c.out("l_crit"))
    c.publish(crit_ci_foundation=fl, crit_ci_manufacture=float(flags[:, NET.idx["manufacture"]].mean()),
              crit_top_cruciality=rows[0][4], crit_sumsq=float(sum(x[4] ** 2 for x in rows)))

# ------------------------------------------------------------------ s-conf
r = Report()
r.line("S-curve, confidence dates and a common cause (A-1371)")
dates = [380, 400, 422, 440, 460, 480, 500, 520, 550]
rows = [[t] + [float((fams[f][1] <= t).mean()) for f in ("lognormal", "tri", "pert")] for t in dates]
r.table(["date d", "lognormal", "triangular", "PERT"], rows, [".0f", ".4f", ".4f", ".4f"])
r.kv("standard error of one entry at p = 0.5", math.sqrt(0.25 / N), ".5f")
r.line()
r.line("Common cause: one factor shared by all log durations, correlation rho")
rows, CC = [], {}
for rho in c.SCH["rho_grid"]:
    rngc = np.random.default_rng(SEED + 100 + int(10 * rho))
    # [start: common]
    Dc = durations("lognormal", rngc, N, rho)
    Lc, _ = NET.lengths(Dc)
    # [end: common]
    q50, s50 = m.quantile_batches(Lc, 0.5, NB)
    q80, s80 = m.quantile_batches(Lc, 0.8, NB)
    q90, s90 = m.quantile_batches(Lc, 0.9, NB)
    mean, se = m.mean_se(Lc)
    CC[rho] = (mean, q50, q80, q90, Lc)
    rows.append([rho, mean, se, Lc.std(ddof=1), q50, q80, s80, q90, float((Lc <= DUE).mean())])
r.line(f"histories n = {N} per row; batches {NB}")
r.table(["rho", "mean", "se", "sd", "P50", "P80", "se P80", "P90", "P(<=422)"], rows, ["", ".2f", ".3f", ".2f", ".1f", ".1f", ".2f", ".1f", ".4f"])
r.line()
r.kv("P80 of rho 0.6 over rho 0", CC[0.6][2] / CC[0.0][2], ".4f")
r.kv("sd of rho 0.6 over rho 0", CC[0.6][4].std(ddof=1) / CC[0.0][4].std(ddof=1), ".3f")
r.kv("mean of rho 0.6 minus rho 0 (the mean barely moves)", CC[0.6][0] - CC[0.0][0], ".3f", "d")
r.line()
r.line("Days to add to the planned 422 d for a given confidence (rho 0 and 0.6)")
rows = []
for p in (0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
    q0, s0 = m.quantile_batches(CC[0.0][4], p, NB)
    q6, s6 = m.quantile_batches(CC[0.6][4], p, NB)
    rows.append([p, q0, s0, q0 - DUE, q6, s6, q6 - DUE])
r.table(["P", "rho 0", "se", "days over 422", "rho 0.6", "se", "days over 422"], rows, [".2f", ".1f", ".2f", ".1f", ".1f", ".2f", ".1f"])
if MAIN:
    r.save(c.out("l_conf"))
    c.publish(conf_p80_rho0=CC[0.0][2], conf_p80_rho06=CC[0.6][2], conf_p90_rho0=CC[0.0][3], conf_p90_rho06=CC[0.6][3],
              conf_p_plan_rho0=float((CC[0.0][4] <= DUE).mean()), conf_p_plan_rho06=float((CC[0.6][4] <= DUE).mean()))

# ------------------------------------------------------------------ s-delay
r = Report()
r.line("The cost of a late finish and the date to announce (A-1372)")
mar = c.C43X["margin_per_exam"]
per_d = c.FDG_DOSES_PER_A / 365.0
lost = mar * per_d / 1e6
stand, early = c.DLY["standby_Mcu_per_d"], c.DLY["early_cost_Mcu_per_d"]
r.kv("margin per exam (Chapter 43 expansion costs)", mar, ".0f", "cu")
r.kv("exams per day (Chapter 5 demand / 365)", per_d, ".3f")
r.kv("lost margin per day of delay", lost, ".5f", "Mcu/d")
r.kv("standby cost per day (assumed)", stand, ".5f", "Mcu/d")
dly = lost + stand
r.kv("delay cost per day, sum", dly, ".5f", "Mcu/d")
r.kv("cost of announcing early, per day", early, ".5f", "Mcu/d")
r.line()
r.line("Expected delay beyond the due day: an option-like payoff E[(T - due)+]")
rows = []
for nm_, Lx in (("lognormal rho 0", fams["lognormal"][1]), ("lognormal rho 0.6", CC[0.6][4]), ("PERT", fams["pert"][1]), ("triangular", fams["tri"][1])):
    ed = m.expected_delay(Lx, DUE)
    pl = float((Lx > DUE).mean())
    # [start: delay]
    pay = np.maximum(Lx - DUE, 0.0)
    # [end: delay]
    se = float(pay.std(ddof=1) / math.sqrt(len(pay)))
    rows.append([nm_, pl, ed, se, ed / max(pl, 1e-12), ed * dly])
r.table(["case", "P(late)", "E[delay] d", "se", "if late, mean d", "cost Mcu"], rows, ["", ".4f", ".3f", ".3f", ".2f", ".4f"])
r.line()
r.line("Plan said 422 d (zero delay in the plan); the expected delay is not zero")
r.kv("deterministic delay at the planned durations", 0.0, ".1f", "d")
r.kv("expected delay, lognormal rho 0", rows[0][2], ".3f", "d")
r.line()
frac = stand / (stand + early)
r.line("The date to announce: minimise standby E[(T-D)+] + early E[(D-T)+]")
r.kv("critical fractile  standby / (standby + early)", frac, ".4f")
Lx = fams["lognormal"][1]
rows = []
for nm_, Ly in (("lognormal rho 0", Lx), ("lognormal rho 0.6", CC[0.6][4]), ("PERT", fams["pert"][1])):
    q, s = m.quantile_batches(Ly, frac, NB)
    cost = lambda Dd: stand * float(np.maximum(Ly - Dd, 0).mean()) + early * float(np.maximum(Dd - Ly, 0).mean())
    rows.append([nm_, q, s, cost(q), cost(DUE), cost(m.quantile_batches(Ly, 0.5, NB)[0]), cost(m.quantile_batches(Ly, 0.9, NB)[0])])
r.table(["case", "D*", "se", "cost at D*", "at 422", "at P50", "at P90"], rows, ["", ".1f", ".2f", ".4f", ".4f", ".4f", ".4f"])
r.line()
r.line("Cost against the announced date, lognormal rho 0")
rows = []
for Dd in (422, 440, 450, 460, 470, 480, 500, 520):
    pay_s = stand * float(np.maximum(Lx - Dd, 0).mean())
    pay_e = early * float(np.maximum(Dd - Lx, 0).mean())
    rows.append([Dd, float((Lx <= Dd).mean()), pay_s, pay_e, pay_s + pay_e])
r.table(["announced d", "P(done)", "standby", "early", "total"], rows, [".0f", ".4f", ".4f", ".4f", ".4f"])
if MAIN:
    r.save(c.out("l_delay"))
    q0 = m.quantile_batches(Lx, frac, NB)
    c.publish(delay_lost_per_d=lost, delay_cost_per_d=dly, delay_expected_lognormal=rows and m.expected_delay(Lx, DUE),
              delay_expected_rho06=m.expected_delay(CC[0.6][4], DUE), delay_fractile=frac, delay_D_star=q0[0], delay_D_star_se=q0[1])
