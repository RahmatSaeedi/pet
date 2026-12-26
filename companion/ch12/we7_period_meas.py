"""WE 12-7 (M): reactivity from a measured stable period (synthetic data).

A synthetic power record (A-225): a +0.20 $ step in the HRR model, sampled
every second, 1 % relative noise. An exponential is fitted over a 120 s
window that starts 60 s (and, for contrast, 10 s) after the step. The
fitted period is converted to reactivity with the inhour equation for
each data set; 200 replicates give the scatter. Synthetic data only.
"""
from __future__ import annotations

import numpy as np

from common import beta_eff, data, model, sets
from homayoun.report import Report


def record(k, p, settle, rng):
    t = np.arange(settle, settle + p["window_s"] + 0.5 * p["dt_s"], p["dt_s"])
    n = model.step_exact(p["rho_dollar"] * beta_eff(), k, t)
    return t, n * (1.0 + p["noise_rel"] * rng.standard_normal(len(t)))


# [start: solve]
def solve():
    p = data.reg("ch12.period_meas")
    k = sets()[0]
    T_true = model.stable_period(p["rho_dollar"] * beta_eff(), k)
    out = {}
    for settle in (p["settle_s"], 10.0):
        rng = np.random.default_rng(p["seed"])
        Ts = np.array([model.fit_period(*record(k, p, settle, rng))[0]
                       for _ in range(p["replicates"])])
        out[settle] = Ts
    T_fit = float(out[p["settle_s"]].mean())
    conv = []
    for kk in sets():
        rho = model.rho_from_period(T_fit, kk)
        lo = model.rho_from_period(T_fit + out[p["settle_s"]].std(ddof=1), kk)
        conv.append((kk.name, rho * 1e5, rho / beta_eff(), rho / kk.beta,
                     abs(rho - lo) / beta_eff() * 100))
    return p, T_true, out, conv
# [end: solve]


def main():
    p, T_true, out, conv = solve()
    r = Report()
    r.line("Synthetic record: +%.2f $ step, HRR families" % p["rho_dollar"])
    r.kv("true stable period", T_true, ".3f", "s")
    for settle, Ts in out.items():
        r.kv(f"fit from {settle:.0f} s: mean T", Ts.mean(), ".3f", "s")
        r.kv("   standard deviation of T", Ts.std(ddof=1), ".3f", "s")
    r.line()
    r.line("Fitted period (60 s wait) converted with each data set")
    r.table(["set", "rho pcm", "book $", "own $", "1 sd cents"], conv,
            ["s", ".2f", ".4f", ".4f", ".3f"])
    r.save("companion/ch12/expected/we7_period_meas.txt")


if __name__ == "__main__":
    main()
