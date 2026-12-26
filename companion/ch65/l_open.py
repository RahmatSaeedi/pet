r"""Lessons f-open, f-flow, f-fcst: classes of open items and Little's law, the arrival-and-closure model of
a backlog, and a forecast from noisy weekly counts (A-1288 ... A-1290).  Raw strings only."""
import math
import random

import common as c
import model as m
from common import Rep as Report

OI, FL, SE, MC = c.OI, c.FL, c.SE, c.MC
MAIN = __name__ == "__main__"
LAM, TAU, CAP = FL["lambda0_per_week"], FL["tau_weeks"], FL["capacity_per_week"]


def classes():
    r = Report()
    D = LAM * TAU
    r.line("classes of open items and Little's law (A-1288, A-1289, A-1290)")
    r.kv("expected discoveries in all, lambda0*tau", D, ".1f")
    rows = []
    for k, f, ages, pb in zip(OI["classes"], OI["share_found"],
                              OI["age_weeks_open"], OI["p_bite"]):
        rows.append([k, f, D * f, sum(ages) / len(ages), pb, D * f * pb])
    r.table(["class", "share", "expected n", "mean age wk", "p bite",
             "E[bites if open]"], rows, ["", ".2f", ".1f", ".2f", ".3f", ".3f"])
    r.line()
    tot = sum(D * f * pb for f, pb in zip(OI["share_found"], OI["p_bite"]))
    r.kv("E[bites] if every item stayed open", tot, ".3f")
    r.kv("E[bites] if only class A closed",
         sum(D * f * pb for f, pb in zip(OI["share_found"][1:], OI["p_bite"][1:])),
         ".3f")
    r.kv("E[bites] if A and B closed",
         D * OI["share_found"][2] * OI["p_bite"][2], ".3f")
    r.line()
    arr, clo = SE["arrivals"], SE["closures"]
    clo2, bl = m.weekly_sim(arr, CAP)
    r.line("Little's law on the typed 24-week series")
    r.kv("weeks", len(arr))
    r.kv("items that arrived", sum(arr))
    r.kv("items closed", sum(clo))
    r.kv("closures reproduced by the capacity rule", clo2 == clo)
    r.kv("backlog at the end", bl[-1])
    r.kv("peak backlog", max(bl))
    r.kv("week of the peak", bl.index(max(bl)) + 1)
    area = sum(bl)
    r.kv("item-weeks waited (sum of end-of-week backlogs)", area)
    r.kv("mean wait per item, area / arrivals", area / sum(arr), ".3f", "weeks")
    r.kv("mean backlog over 24 weeks", area / len(arr), ".3f")
    r.kv("arrival rate over 24 weeks", sum(arr) / len(arr), ".3f", "per week")
    r.kv("L = lambda W check: mean backlog", sum(arr) / len(arr) * area / sum(arr),
         ".3f")
    r.line()
    r.line("the same law inside a steady state: 9 items per week, mean age 3 weeks")
    r.kv("mean backlog", 9 * 3.0, ".1f")
    if MAIN:
        r.save(c.out("l_open"))
    return bl


def flow():
    r = Report()
    r.line("arrival and closure model, continuous form (A-1289)")
    r.kv("lambda0", LAM, ".1f", "per week")
    r.kv("tau", TAU, ".1f", "weeks")
    r.kv("capacity c", CAP, ".1f", "per week")
    r.kv("total discoveries lambda0*tau", LAM * TAU, ".1f")
    ts = m.peak_time(LAM, TAU, CAP)
    r.kv("peak time t* = tau ln(lambda0/c)", ts, ".3f", "weeks")
    r.kv("peak backlog tau (lambda0 - c - c ln(lambda0/c))",
         m.peak_backlog(LAM, TAU, CAP), ".3f")
    r.kv("N(t*) from the formula for N(t)", m.backlog_continuous(LAM, TAU, CAP, ts),
         ".3f")
    t0 = m.clearing_time(LAM, TAU, CAP)
    r.kv("clearing time, root of N(t) = 0", t0, ".3f", "weeks")
    r.kv("upper bound D / c", LAM * TAU / CAP, ".3f", "weeks")
    r.kv("N at the clearing time", m.backlog_continuous(LAM, TAU, CAP, t0), ".2e")
    r.line()
    r.line("sweep of the closure capacity")
    rows = []
    for cap in (6, 9, 12, 16, 20, 24.0001):
        if cap >= LAM:
            rows.append([cap, 0.0, 0.0, 0.0, 0.0])
            continue
        rows.append([cap, m.peak_time(LAM, TAU, cap), m.peak_backlog(LAM, TAU, cap),
                     m.clearing_time(LAM, TAU, cap), LAM * TAU / cap])
    r.table(["c", "t* wk", "N peak", "clear wk", "D/c wk"], rows,
            [".0f", ".2f", ".2f", ".2f", ".2f"])
    r.line()
    r.line("sweep of tau at c = 9")
    rows = []
    for tau in (3.0, 5.0, 8.0):
        rows.append([tau, LAM * tau, m.peak_backlog(LAM, tau, CAP),
                     m.clearing_time(LAM, tau, CAP)])
    r.table(["tau", "D", "N peak", "clear wk"], rows, [".0f", ".0f", ".2f", ".2f"])
    r.line()
    n, k = 0.0, 0
    bl = []
    # [start: weekly]
    while k < 60:
        k += 1
        a = m.flow_arrivals_expected(LAM, TAU, k)
        x = min(CAP, n + a)
        n = n + a - x
        bl.append(n)
    # [end: weekly]
    pk = max(range(len(bl)), key=lambda i: bl[i])
    r.line("weekly accounting with the expected arrivals (no noise)")
    r.kv("peak backlog", bl[pk], ".3f")
    r.kv("week of the peak", pk + 1)
    r.kv("first week with backlog below 0.5", next(i + 1 for i in range(pk, 60) if bl[i] < 0.5))
    r.kv("sum of expected arrivals over 60 weeks",
         sum(m.flow_arrivals_expected(LAM, TAU, j) for j in range(1, 61)), ".3f")
    r.kv("lambda0 tau (1 - e^(-60/tau))", LAM * TAU * (1 - math.exp(-60 / TAU)), ".3f")
    if MAIN:
        r.save(c.out("l_flow"))


def forecast():
    r = Report()
    K = SE["observed_weeks"]
    arr_all = SE["arrivals"]
    obs = arr_all[:K]
    r.line("forecast from the first eight weeks (A-1290)")
    r.kv("observed weeks", K)
    r.kv("arrivals seen", obs)
    clo, bl = m.weekly_sim(obs, CAP)
    r.kv("backlog at the end of week 8", bl[-1])
    r.kv("peak so far", max(bl))
    icpt, slope, se = m.fit_log_linear(obs)
    r.line()
    r.line("log-linear fit of ln(a_k) on k, weeks with a_k > 0")
    r.kv("slope", slope, ".4f")
    r.kv("standard error of slope", se, ".4f")
    r.kv("tau = -1/slope", -1.0 / slope, ".3f", "weeks")
    tau, D = m.fit_poisson_rate(obs)
    r.line()
    r.line("Poisson maximum likelihood, a_k ~ Poisson(D w_k(tau))")
    r.kv("tau", tau, ".3f", "weeks")
    r.kv("D (all discoveries)", D, ".2f")
    r.kv("already found in 8 weeks", sum(obs))
    r.kv("expected still to come, D e^(-8/tau)", D * math.exp(-K / tau), ".2f")
    r.kv("true tau and D of the generator", f"{TAU:.1f} and {LAM * TAU:.1f}")
    wk = m.tail_clear_week(obs, CAP, D, tau)
    r.kv("forecast: first week with backlog below 0.5", wk)
    r.kv("realised: first week the typed backlog is zero",
         m.realised_clear_week(arr_all, CAP))
    r.kv("naive forecast, current backlog over (c - mean of last 3)",
         m.naive_clear_week(obs, CAP), ".2f")
    r.line()
    n = MC["n"] // 10
    rng = random.Random(MC["seed"])
    err_ml, err_nv, fc = [], [], []
    # [start: calib]
    for _ in range(n):
        a = [m.poisson_draw(rng, m.flow_arrivals_expected(LAM, TAU, k))
             for k in range(1, 61)]
        real = m.realised_clear_week(a, CAP)
        t_h, D_h = m.fit_poisson_rate(a[:K])
        f_ml = m.tail_clear_week(a[:K], CAP, D_h, t_h)
        f_nv = m.naive_clear_week(a[:K], CAP)
        err_ml.append(f_ml - real)
        err_nv.append(f_nv - real)
        fc.append(real)
    # [end: calib]
    def stats(e):
        mu = sum(e) / len(e)
        sd = math.sqrt(sum((x - mu) ** 2 for x in e) / (len(e) - 1))
        return mu, sd
    r.line(f"calibration: {n} simulated projects, true model, 8 weeks observed")
    r.kv("simulations", n)
    for name, e in (("likelihood forecast", err_ml), ("naive linear", err_nv)):
        mu, sd = stats(e)
        r.kv(f"{name}: mean error (forecast minus realised)", mu, ".3f", "weeks")
        r.kv(f"{name}: standard error of that mean", sd / math.sqrt(n), ".3f")
        r.kv(f"{name}: sd of error", sd, ".3f", "weeks")
        r.kv(f"{name}: share within 1 week", sum(1 for x in e if abs(x) <= 1) / n,
             ".4f")
        r.kv(f"{name}: share forecasting too early", sum(1 for x in e if x < -0.5) / n,
             ".4f")
    r.kv("mean realised clearing week", sum(fc) / n, ".3f")
    es = sorted(err_ml)
    r.kv("5 % and 95 % points of the likelihood error",
         f"{es[int(0.05 * n)]:.2f} and {es[int(0.95 * n)]:.2f}")
    if MAIN:
        r.save(c.out("l_fcst"))


if __name__ == "__main__":
    classes()
    flow()
    forecast()
