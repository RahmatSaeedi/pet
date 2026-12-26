"""WE 1-5 (N): 10-year demand with uncertainty (triangular inputs, Monte Carlo).

N(t) = N_need * m_I * m_f * m_n * (1+g)^t * L(t),
L(t) = 1 / (1 + (1/s0 - 1) exp(-r t))   (eq-ch01-logistic, as a fraction)
t = 0 is the first operating year. Two seeds; only digits that agree are
quoted in the text.
"""
from __future__ import annotations

import numpy as np

import inputs
from inputs import data, model
from homayoun.report import Report, write_csv

N_SAMPLES, SEED1, SEED2 = data.reg("ch01_teaching.mc_samples")   # A-019
YEARS = np.arange(10)


def tri(key, u):
    a, c, b = data.reg(f"epi.{key}")
    return model.tri_sample(a, c, b, u)


# [start: solve]
def simulate(seed: int):
    rng = np.random.default_rng(seed)
    u = rng.random((6, N_SAMPLES))
    need0 = sum(v for _, v in model.epi_scans(
        data.reg("campus.catchment_population"), inputs.indications()))
    m = tri("mc_incidence_mult", u[0]) * tri("mc_fraction_mult", u[1]) \
        * tri("mc_scans_mult", u[2])
    g = tri("mc_population_growth", u[3])
    s0 = tri("mc_start_fraction", u[4])
    r = tri("mc_adoption_rate", u[5])
    t = YEARS[:, None]
    frac = 1.0 / (1.0 + (1.0 / s0 - 1.0) * np.exp(-r * t))
    n = need0 * m * (1.0 + g) ** t * frac          # shape (years, samples)
    return need0, n


def summary(n, cap2, cap3):
    p10, p50, p90 = np.percentile(n, [10, 50, 90], axis=1)
    over2 = (n > cap2).mean(axis=1)
    over3 = (n > cap3).mean(axis=1)
    return p10, p50, p90, over2, over3
# [end: solve]


KEYS = ["mc_incidence_mult", "mc_fraction_mult", "mc_scans_mult",
        "mc_population_growth", "mc_start_fraction", "mc_adoption_rate"]
U_HAND = [0.3, 0.5, 0.5, 0.5, 0.5, 0.5]       # one "world" checked by hand


def one_world(u, year=10):
    """Demand of one sampled world (eq-ch01-demand-path) for given uniforms."""
    need0 = sum(v for _, v in model.epi_scans(
        data.reg("campus.catchment_population"), inputs.indications()))
    x = [float(tri(k, ui)) for k, ui in zip(KEYS, u)]
    t = year - 1
    frac = 1.0 / (1.0 + (1.0 / x[4] - 1.0) * np.exp(-x[5] * t))
    return x, need0 * x[0] * x[1] * x[2] * (1.0 + x[3]) ** t * frac


def main():
    per_day = model.capacity_per_day(1, data.reg("pet.day_hours"),
                                     data.reg("pet.availability"),
                                     data.reg("pet.slot_min"))
    wd = data.reg("campus.work_days")
    cap2 = per_day * data.reg("pet.scanners") * wd
    cap3 = per_day * data.reg("pet.scanners_expansion") * wd
    need0, n1 = simulate(SEED1)
    _, n2 = simulate(SEED2)
    s1 = summary(n1, cap2, cap3)
    s2 = summary(n2, cap2, cap3)
    r = Report()
    r.line(f"Need N_need (central inputs) = {need0:.0f} scans/a; "
           f"{N_SAMPLES} samples, seeds {SEED1} and {SEED2}")
    r.line(f"Capacity: 2 scanners {cap2:.0f}, 3 scanners {cap3:.0f} scans/a")
    r.line()
    rho_p = data.reg("ch01_teaching.planned_utilization")      # A-000
    plan2 = rho_p * cap2
    over_p = (n1 > plan2).mean(axis=1)
    tab = []
    for k, y in enumerate(YEARS):
        tab.append([int(y) + 1, s1[0][k], s1[1][k], s1[2][k], 100 * s1[3][k],
                    100 * s1[4][k], s2[1][k], 100 * over_p[k]])
    r.table(["year", "P10", "P50", "P90", "P>cap2 %", "P>cap3 %", "P50 seed2",
             "P>plan2 %"], tab, ["d", ".0f", ".0f", ".0f", ".0f", ".0f", ".0f", ".0f"])
    r.line()
    first2 = next((int(y) + 1 for k, y in enumerate(YEARS) if s1[1][k] > cap2), None)
    first90 = next((int(y) + 1 for k, y in enumerate(YEARS) if s1[2][k] > cap2), None)
    r.kv("first year P50 > 2-scanner capacity", first2 if first2 else "none")
    r.kv("first year P90 > 2-scanner capacity", first90 if first90 else "none")
    p50p = next((int(y) + 1 for k, y in enumerate(YEARS) if s1[1][k] > plan2), None)
    p90p = next((int(y) + 1 for k, y in enumerate(YEARS) if s1[2][k] > plan2), None)
    r.kv(f"planning capacity, rho* = {rho_p:g}, 2 scanners", plan2, ".0f", "scans/a")
    r.kv("first year P50 > planning capacity", p50p if p50p else "none")
    r.kv("first year P90 > planning capacity", p90p if p90p else "none")
    risk, lead = data.reg("ch01_teaching.third_scanner")       # A-019
    ready = next(int(y) + 1 for k, y in enumerate(YEARS) if s1[3][k] > risk)
    r.kv(f"third scanner ready at the start of year (risk {risk:g})", ready)
    r.kv(f"order at the start of year (lead time {lead} a)", ready - lead)
    r.kv("year-10 P50 seed 1 / seed 2", s1[1][-1] / s2[1][-1], ".4f")
    r.kv("std. error of a 50 % probability", 100 * (0.25 / N_SAMPLES) ** 0.5, ".2f",
         "% points")
    r.kv("analytic mean of m (product)", np.prod(
        [model.tri_mean(*data.reg(f"epi.{k}")) for k in
         ("mc_incidence_mult", "mc_fraction_mult", "mc_scans_mult")]), ".4f")
    x, n10 = one_world(U_HAND)
    r.line()
    r.line("One world by hand, u = " + ", ".join(f"{v:g}" for v in U_HAND))
    r.line("  samples: " + "  ".join(f"{v:.5g}" for v in x))
    r.kv("  year-10 demand of this world", n10, ".0f", "scans/a")
    r.save("companion/ch01/expected/we5_mc.txt")
    write_csv("diagrams/data/ch01-demand-mc.csv",
              ["year", "p10", "p50", "p90", "cap2", "cap3"],
              [[int(y) + 1, s1[0][k], s1[1][k], s1[2][k], cap2, cap3]
               for k, y in enumerate(YEARS)])


if __name__ == "__main__":
    main()
