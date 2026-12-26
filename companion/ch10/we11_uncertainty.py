"""WE 10-11 (M): how well do we know the trap flux? Uncertainty from the
water constants.

Equivalent cylinder with the benchmark trap (A-181). Two views:
  1. source-to-source: replace EIR's thermal D2 and Sigma_a2 of water (trap
     and reflector) by ANL's thermal-group values (TECDOC-233 F-1 Table 9);
  2. Monte Carlo: D1, D2, Sigma_a2 and Sigma_1->2 of water each multiplied
     by an independent normal factor with a 5 % standard deviation (A-186).
Outputs: k and the trap-centre thermal flux relative to the fuel average.
"""
from __future__ import annotations

import numpy as np

from common import data, hrr_solve, model, trap_radius_one_position, water
from homayoun.report import Report

SEED = 20261119


def ratio(m):
    return m["phi2_centre"] / m["phi2_fuel"]


# [start: solve]
def solve():
    rt = trap_radius_one_position()
    _, m0 = hrr_solve(rt)
    anl = data.reg("hrr_xs2g.anl_water_3g")
    w_anl = model.replace(water(), D2=anl[2], Sa2=anl[5])
    _, m_anl = hrr_solve(rt, refl=w_anl, trap=w_anl)
    rng = np.random.default_rng(SEED)
    sd = data.reg("ch10.xs_rel_unc")
    n = int(data.reg("ch10.mc_samples"))
    ks, rs = [], []
    for _ in range(n):
        f = 1 + sd * rng.standard_normal(4)
        w = water()
        w = model.replace(w, D1=w.D1 * f[0], D2=w.D2 * f[1],
                          Sa2=w.Sa2 * f[2], S12=w.S12 * f[3])
        _, m = hrr_solve(rt, refl=w, trap=w, h=0.2)
        ks.append(m["k"])
        rs.append(ratio(m))
    _, m_coarse = hrr_solve(rt, h=0.2)
    return m0, m_anl, np.array(ks), np.array(rs), m_coarse, n, sd
# [end: solve]


def main():
    m0, m_anl, ks, rs, mc, n, sd = solve()
    r = Report()
    r.line("Benchmark trap; ratio = trap-centre phi2 / fuel-average phi2")
    r.table(["case", "k", "ratio"],
            [["EIR water (base)", m0["k"], ratio(m0)],
             ["ANL thermal D, Sa of water", m_anl["k"], ratio(m_anl)]],
            ["s", ".5f", ".4f"])
    r.kv("change of the ratio (ANL/EIR - 1)", ratio(m_anl) / ratio(m0) - 1,
         "+.4f")
    r.line()
    r.line(f"Monte Carlo, {n} samples, 5 % (1 sd) on D1, D2, Sa2, S12 of water")
    r.line("(mesh 0.2 cm for speed; base case on that mesh shown)")
    r.table(["quantity", "base h=0.2", "mean", "sd", "P5", "P95"],
            [["k", mc["k"], ks.mean(), ks.std(ddof=1),
              np.percentile(ks, 5), np.percentile(ks, 95)],
             ["ratio", ratio(mc), rs.mean(), rs.std(ddof=1),
              np.percentile(rs, 5), np.percentile(rs, 95)]],
            ["s", ".5f", ".5f", ".5f", ".5f", ".5f"])
    r.kv("relative sd of the ratio", rs.std(ddof=1) / rs.mean(), ".4f")
    r.kv("relative sd of k", ks.std(ddof=1) / ks.mean(), ".5f")
    r.save("companion/ch10/expected/we11_uncertainty.txt")


if __name__ == "__main__":
    main()
