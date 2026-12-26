"""Lesson c-counting: uncertainty budget of the relative method and the
Currie limit expressed as a concentration (counting statistics, the limits
and the GUM belong to Chapter 30; this lesson only ASSEMBLES them for NAA).
Output: expected/l_c_budget.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_c_relative as rel


def main():
    r, pos, a, n_per_ug, rate = rel.scenario()
    n_x, n_std = rel.expected_counts()
    lam = a["lam"]
    rep = Report()
    rep.line("Relative method, Mn-56 (position %s): uncertainty budget"
             % r["position"])
    parts = {
        "counting, sample": 1.0 / math.sqrt(n_x),
        "counting, standard": 1.0 / math.sqrt(n_std),
        "standard mass": r["std_mass_rel_unc"],
        "decay times (D ratio)": lam * math.sqrt(2.0) * r["timing_unc_s"],
        "flux ratio sample/standard": r["flux_ratio_rel_unc"],
    }
    tot2 = sum(v * v for v in parts.values())
    rows = [[k, v * 100, v * v / tot2 * 100] for k, v in parts.items()]
    rep.table(["source", "rel unc %", "share of variance %"], rows,
              ["s", ".4f", ".2f"])
    rep.kv("combined relative uncertainty, percent (quadrature)", math.sqrt(tot2) * 100, ".3f")
    rep.kv("counting alone, percent", math.sqrt(parts["counting, sample"] ** 2
           + parts["counting, standard"] ** 2) * 100, ".3f")
    rep.line()
    f_s = m.sdc(lam, r["t_irr_s"], r["decay_sample_s"], r["t_count_s"])
    f_t = m.sdc(lam, r["t_irr_s"], r["decay_std_s"], r["t_count_s"])
    n_per_ug_sample = n_std / r["std_mn_ug"] * (f_s["S"] * f_s["D"] * f_s["C"]) / (
        f_t["S"] * f_t["D"] * f_t["C"])
    rep.kv("net peak counts per ug Mn in the sample (equal flux)", n_per_ug_sample, ".1f")
    k = 1.645
    b, rho = r["currie_background_counts"], r["currie_rho"]
    lc = k * math.sqrt(b * (1 + rho))
    ld = 2 * lc + k * k
    rep.kv("Currie L_C (counts), B = %g, rho = %g" % (b, rho), lc, ".2f")
    rep.kv("Currie L_D (counts)", ld, ".2f")
    rep.kv("detectable Mn mass (ug)", ld / n_per_ug_sample, ".3e")
    rep.kv("detectable Mn content (ug/g) in 0.200 g", ld / n_per_ug_sample / r["mass_g"], ".3e")
    rep.kv("timing error 60 s on one decay time, relative effect of D, percent",
           lam * 60.0 * 100, ".3f")
    rep.save("companion/ch31/expected/l_c_budget.txt")


if __name__ == "__main__":
    main()
