r"""Chapter 73, step 4: number of records, comparison region, step in a series, small cells, many indicators."""
import math

import numpy as np

import common as c
import model as m

K, W = c.RE, c.ITS


def power_sim(rng, p1, p2, n, runs=200000):
    a, b = rng.binomial(n, p1, runs) / n, rng.binomial(n, p2, runs) / n
    pb = (a + b) / 2
    return float((np.abs(a - b) > 1.96 * np.sqrt(2 * pb * (1 - pb) / n)).mean())


def did_all():
    a, b = c.DID["campus"], c.DID["other"]
    return dict(naive=a[2] - a[1], other=b[2] - b[1], did=m.did(a[1], a[2], b[1], b[2]), pre=m.did(a[0], a[1], b[0], b[1]))


def series(rng, t0=None, n=None, rho=None):
    n, t0 = n or W["n_months"], W["t0"] if t0 is None else t0
    t = np.arange(n)
    return W["level"] + W["pre_slope"] * t + W["level_change"] * (t >= t0) + m.ar1_noise(rng, n, W["rho"] if rho is None else rho, W["noise_sd"])


def its_mc(t0=None, n=None, rho=None):
    n, t0 = n or W["n_months"], W["t0"] if t0 is None else t0
    rng = np.random.default_rng(W["seed"])
    q = m.Phiinv(.975)
    est, se, hit, hitn = [], [], 0, 0
    for _ in range(W["mc_runs"]):
        f = m.its_fit(series(rng, t0, n, rho), t0)
        b, s, sn = f["b"][2], f["se_ols"][2], f["se_nw"][2]
        est.append(b); se.append(s)
        hit += abs(b - W["level_change"]) <= q * s
        hitn += abs(b - W["level_change"]) <= q * sn
    N = W["mc_runs"]
    return dict(mean=np.mean(est), sd=np.std(est, ddof=1), se=np.mean(se), cover=hit / N, cover_nw=hitn / N, runs=N)


def step_sd_exact(t0=None, n=None):
    """sd of the least-squares step for the known noise: no simulation"""
    n, t0 = n or W["n_months"], W["t0"] if t0 is None else t0
    X = m.its_design(n, t0)
    H = np.linalg.inv(X.T @ X) @ X.T
    i = np.arange(n)
    V = W["noise_sd"] ** 2 * W["rho"] ** np.abs(i[:, None] - i[None])
    return math.sqrt((H @ V @ H.T)[2, 2]), math.sqrt((H @ H.T)[2, 2]) * W["noise_sd"]


if __name__ == "__main__":
    R = c.Rep()
    p1, p2, n0 = K["p_before"], K["p_after"], K["n_small"]
    R.line("How many records?")
    R.kv("same rate 0.07, 100 slots each: differ by >= 2", m.p_diff_at_least(n0, .07, 2), ".3f", width=50)
    R.kv("sd of one count of 100 at 0.07", math.sqrt(n0 * .07 * .93), ".2f")
    n = m.n_per_period(p1, p2)
    N = math.ceil(n)
    rng = np.random.default_rng(73)
    R.kv("records in each period for power 0.80", n, ".1f", width=50).kv("power, simulated", power_sim(rng, p1, p2, N), ".4f")
    for k in (100, 500, 2250):
        R.kv(f"power with {k} slots each", power_sim(rng, p1, p2, k), ".3f")
    R.kv("days at 18 slots a day", N / K["slots_per_day"], ".1f").kv("days if a whole day is one record", f"{N} days = {N / c.WORK_DAYS:.1f} years")
    g = m.mixed_day_effect(p1, .03, K["slots_per_day"])
    R.kv("3 of the 8 points are whole days: effect", f"{g:.2f}; {N * g / K['slots_per_day']:.0f} days in each period", width=42)
    R.line().line("Comparison region")
    for k, v in did_all().items():
        R.kv(k, v, "+.1f", "d")
    a, b = c.DID["campus"], c.DID["other"]
    R.kv("same idea in ratios", a[2] - a[1] * b[2] / b[1], "+.2f", "d")
    R.line().line("Step in a series of 48 months")
    a = its_mc()
    for k, v in a.items():
        R.kv(k, v, ".4f")
    ex, wn = step_sd_exact()
    R.kv("exact sd of the step", ex, ".4f").kv("sd if months were independent", wn, ".4f").kv("coverage from the two", 2 * m.Phi(1.96 * a["se"] / ex) - 1, ".3f")
    for rho in (0.0, 0.2, 0.7):
        R.kv(f"coverage with correlation {rho:g}", its_mc(rho=rho)["cover"], ".3f")
    f = m.its_fit(series(np.random.default_rng(7301)), W["t0"])
    R.kv("one series: step, se", f"{f['b'][2]:.2f}, {f['se_ols'][2]:.2f}")
    R.line().line("Small cells")
    lam, k = c.PR["monthly_mean"], c.PR["small_cell_k"]
    for nm, x in (("month", lam), ("quarter", 3 * lam), ("year", 12 * lam)):
        R.kv(f"chance of 1..{k - 1} people, {nm}", m.share_suppressed(x, k), ".4f")
    R.line().line("Many indicators, nothing changed")
    for q in (1, 5, 20):
        R.kv(f"{q} indicators: at least one 'result'", m.any_false_alarm(q), ".3f")
    R.kv("20 indicators: at least one looks BETTER", m.any_false_alarm(20, .025), ".3f", width=42)
    R.save(c.out("l_number"))
