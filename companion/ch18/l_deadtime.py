"""Lesson sec-ch18-d-deadtime: the two-source method (eq-ch18-twosrc), its
statistical weakness, the decaying-source straight line (eq-ch18-decay-line)
and dead time when the rate decays during one count.

    python companion/ch18/l_deadtime.py
"""
import math

import numpy as np

from common import Report, csv, model, save, t18


def two_source_record(rec, seed):
    """Observed rates of the four measurements (non-paralyzable truth)."""
    rng = np.random.default_rng(seed)
    tau, t = rec["tau_true_s"], rec["t_count_s"]
    trues = {"m1": rec["n1_cps"] + rec["nb_cps"], "m2": rec["n2_cps"] + rec["nb_cps"],
             "m12": rec["n1_cps"] + rec["n2_cps"] + rec["nb_cps"], "mb": rec["nb_cps"]}
    obs = {}
    for k, n in trues.items():
        mean = model.nonpar_obs(n, tau) * t
        obs[k] = rng.poisson(mean) / t
    return obs


def decaying_record(rec, seed):
    rng = np.random.default_rng(seed)
    tau, lam, n0 = rec["tau_true_s"], rec["decay_lambda_per_s"], rec["decay_n0_cps"]
    ts = np.array(rec["decay_times_s"], dtype=float)
    tc = 60.0
    m = np.array([rng.poisson(model.nonpar_obs(n0 * math.exp(-lam * t), tau) * tc) / tc
                  for t in ts])
    return ts, m


def main() -> None:
    rep = Report()
    rec = t18("deadtime_record")
    tau = rec["tau_true_s"]
    obs = two_source_record(rec, rec["seed"])
    rep.line("Two-source record (synthetic, non-paralyzable, tau = "
             f"{tau*1e6:.1f} us, {rec['t_count_s']:.0f} s each)")
    rep.table(["measurement", "observed 1/s"],
              [[k, v] for k, v in obs.items()], ["s", ".2f"])
    t_first = model.two_source_tau_first(obs["m1"] - obs["mb"], obs["m2"] - obs["mb"],
                                         obs["m12"] - obs["mb"])
    t_exact = model.two_source_tau(obs["m1"], obs["m2"], obs["m12"], obs["mb"])
    t_par = model.two_source_tau_par(obs["m1"], obs["m2"], obs["m12"])
    rep.kv("tau, first-order formula", t_first * 1e6, ".3f", "us")
    rep.kv("tau, exact non-paralyzable", t_exact * 1e6, ".3f", "us")
    rep.kv("tau, paralyzable (bisection)", t_par * 1e6, ".3f", "us")
    rep.line()
    # statistical spread of the method: repeat the whole record
    est = []
    for s in range(2000):
        o = two_source_record(rec, 10000 + s)
        est.append(model.two_source_tau(o["m1"], o["m2"], o["m12"], o["mb"]))
    est = np.array(est)
    rep.line("Repeating the record 2000 times (counting noise only)")
    rep.kv("mean of tau estimates", float(est.mean()) * 1e6, ".3f", "us")
    rep.kv("standard deviation", float(est.std()) * 1e6, ".3f", "us")
    rep.kv("relative standard deviation", float(est.std() / est.mean()) * 100, ".2f", "%")
    m1, m2, m12 = (model.nonpar_obs(rec["n1_cps"], tau), model.nonpar_obs(rec["n2_cps"], tau),
                   model.nonpar_obs(rec["n1_cps"] + rec["n2_cps"], tau))
    rep.kv("lost counts m1+m2-m12 (noise-free)", m1 + m2 - m12, ".2f", "1/s")
    rep.kv("u of that difference (Poisson)",
           math.sqrt((m1 + m2 + m12) / rec["t_count_s"]), ".3f", "1/s")
    rep.line()
    # decaying source
    ts, m = decaying_record(rec, rec["seed"] + 1)
    lam = rec["decay_lambda_per_s"]
    n0_fit, tau_fit = model.decaying_source_line(ts, m, lam)
    rep.line("Decaying source: y = m e^{lambda t} against m (straight line)")
    rows, crow = [], []
    for t, mm in zip(ts, m):
        rows.append([t, mm, mm * math.exp(lam * t)])
        crow.append([float(mm), float(mm * math.exp(lam * t))])
    rep.table(["t s", "m 1/s", "m e^(lt) 1/s"], rows, [".0f", ".1f", ".1f"])
    rep.kv("intercept n0", n0_fit, ".1f", "1/s")
    rep.kv("tau from slope / intercept", tau_fit * 1e6, ".3f", "us")
    csv("deadtime-decay", ["m", "y"], crow)
    rep.line()
    # rate decaying during one count: correct the mean rate or the integral?
    rep.line("Dead time during a count of a decaying source (non-paralyzable)")
    n0, tc = 5.0e4, 3600.0
    for name, th in (("In-116m-like, T1/2 54 min", 54.29 * 60), ("T1/2 10 min", 600.0)):
        lm = math.log(2) / th
        tt = np.linspace(0, tc, 20001)
        n = n0 * np.exp(-lm * tt)
        true_c = float(np.trapezoid(n, tt))
        obs_c = float(np.trapezoid(n / (1 + n * tau), tt))
        m_bar = obs_c / tc
        naive = model.nonpar_true(m_bar, tau) * tc
        rep.line(name)
        rep.kv("  true counts", true_c, ".5e")
        rep.kv("  observed counts", obs_c, ".5e")
        rep.kv("  mean-rate correction, error", (naive / true_c - 1) * 100, ".3f", "%")
    # plot data: observed vs true for both models
    rows = []
    for n in np.logspace(3, 6.5, 120):
        rows.append([float(n), model.nonpar_obs(n, tau), model.par_obs(n, tau)])
    csv("deadtime", ["n", "m_nonpar", "m_par"], rows)
    save(rep, "l_deadtime")


if __name__ == "__main__":
    main()
