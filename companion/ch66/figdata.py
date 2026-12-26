"""Plot data of the Chapter 66 figures (diagrams/data/ch66-*.csv)."""
import math

import numpy as np

import common as c
import l_best as lb
import model as m
from homayoun.report import write_csv


def csv(name):
    return f"diagrams/data/ch66-{name}.csv"


def main():
    eta, k, cf = 10000.0, 2.5, float(c.POL["cost_ratio"])
    mu = m.mttf_weibull(eta, k)
    rows = []
    for T in range(1000, 20001, 250):
        rows.append([T / 1000, m.age_cost_rate(T, eta, k, cf) * mu / cf, m.age_cost_rate(T, mu, 1.0, cf) * mu / cf])
    write_csv(csv("policy"), ["T", "worn", "const"], rows)
    lam, t = c.COMP["sensor_per_h"], c.TEST["test_downtime_h"]
    write_csv(csv("hidden"), ["T", "U", "a", "b"], [[T / 1000, 1000 * m.ff_unavail(lam, T, t), 1000 * lam * T / 2, 1000 * t / T] for T in range(150, 8800, 50)])
    # one invented wear path (seed chosen for a readable picture: crosses the alert some weeks before the limit)
    C, W = c.CM, c.A("warning")
    rng = np.random.default_rng(192)
    x, X, tt = 0.0, [0.0], [0]
    while x < C["threshold"] and len(tt) < 600:
        x += C["drift_per_d"] + C["process_sd"] * rng.standard_normal()
        X.append(max(x, 0.0))
        tt.append(tt[-1] + 1)
    write_csv(csv("drift"), ["t", "x"], [[a, b] for a, b in zip(tt, X)])
    R = [[d, max(0.0, X[d] + C["meas_sd"] * rng.standard_normal())] for d in tt[14::14]]
    write_csv(csv("read"), ["t", "y"], R)
    al = next(d for d, y in R if y >= 6)
    print("failure day", tt[-1], "alert day", al, [round(y, 1) for _, y in R])
    rows = []
    for b in range(0, 401, 10):
        Sg, _ = m.greedy_stock(lb.MU, lb.PR, 2 * b)
        ev = [min(int((2 * b / 7) // p), 40) for p in lb.PR]
        rows.append([b, lb.tot(Sg), lb.tot(ev)])
    write_csv(csv("budget"), ["b", "rule", "even"], rows)
    n, l62 = c.OB["n_units"], c.OB["lam_per_year"]
    rows = []
    for y in range(2, 31, 2):
        q = n * l62 * y
        rows.append([y, q, next(s for s in range(200) if c.m62.pois_cdf(s, q) >= 0.95)])
    write_csv(csv("lastbuy"), ["y", "mu", "S"], rows)
    P0 = c.SK["p0"]
    write_csv(csv("forget"), ["t", "routine", "rare", "emergency"],
              [[d] + [m.forget(P0, c.SK["tau_d"][q], d) for q in ("routine", "rare", "emergency")] for d in range(0, 501, 10)])
    # wall programme printed by l_prog
    tw, yw = [0, 5, 10, 15, 20], [2.084, 1.943, 1.784, 1.737, 1.568]
    a, b, s2, tb, sxx = m.ols_line(tw, yw)
    rows = []
    for t_ in range(0, 46, 1):
        h = 2.353 * math.sqrt(s2 * (1 + 1 / 5 + (t_ - tb) ** 2 / sxx))
        rows.append([t_, a + b * t_, a + b * t_ - h, a + b * t_ + h, 2 - 0.02 * t_])
    write_csv(csv("wall"), ["t", "fit", "lo", "hi", "true"], rows)
    write_csv(csv("wallpts"), ["t", "w"], list(map(list, zip(tw, yw))))


if __name__ == "__main__":
    main()
