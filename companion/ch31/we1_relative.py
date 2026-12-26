"""Worked example 31-1 (M): manganese in a sample by the relative method, with
its own synthetic record (register ch31.examples.we1, tag c), the flux ratio and
a combined uncertainty. Output: expected/we1_relative.txt
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, data, m

U_MASS, U_FLUX = 0.010, 0.015       # relative, as in the lesson (register naa_relative)


# [start: solve]
def estimate(cx, cs, r, lam):
    """Mn in ug/g by the relative method, without and with the flux ratio."""
    fx = m.sdc(lam, r["t_irr_s"], r["decay_sample_s"], r["t_count_s"])
    fs = m.sdc(lam, r["t_irr_s"], r["decay_std_s"], r["t_count_s"])
    ax = cx / (fx["S"] * fx["D"] * fx["C"])
    as_ = cs / (fs["S"] * fs["D"] * fs["C"])
    w_plain = r["std_mn_ug"] * (ax / as_) / r["mass_g"]
    return w_plain, w_plain / r["flux_ratio_sample_over_std"]
# [end: solve]


def record(r):
    """Synthetic net counts (sample, standard): forward model with Poisson noise."""
    pos, a = c.position(r["position"]), c.analyte("Mn-56")
    n_ug = data.constant("NA_per_mol") / a["M"] * 1e-6
    rate = m.hogdahl_rate(a["s0"], a["i0"], pos["phi_th"], pos["f"])
    rest = (a["lam"], a["gam"], r["eff_peak"], r["t_irr_s"])
    n_s = m.counts(r["std_mn_ug"] * n_ug, rate, *rest, r["decay_std_s"], r["t_count_s"])
    n_x = m.counts(r["true_mn_ug_per_g"] * r["mass_g"] * n_ug, rate * r["flux_ratio_sample_over_std"],
                   *rest, r["decay_sample_s"], r["t_count_s"])
    rng = np.random.default_rng(r["seed"])
    return int(rng.poisson(n_x)), int(rng.poisson(n_s)), a["lam"]


def main():
    r = c.reg("examples")["we1"]
    q = c.reg("naa_relative")
    assert (q["std_mass_rel_unc"], q["flux_ratio_rel_unc"]) == (U_MASS, U_FLUX)
    cx, cs, lam = record(r)
    rep = Report()
    rep.line("WE 31-1: Mn by the relative method, synthetic record")
    rep.kv("lambda (1/s)", lam, ".5e")
    rep.kv("net counts sample", cx, "d")
    rep.kv("net counts standard", cs, "d")
    rows = []
    for nm, dec in (("sample", r["decay_sample_s"]), ("standard", r["decay_std_s"])):
        f = m.sdc(lam, r["t_irr_s"], dec, r["t_count_s"])
        rows.append([nm, f["S"], f["D"], f["C"]])
    rep.table(["", "S", "D", "C"], rows, ["s", ".5f", ".5f", ".5f"])
    w_plain, w = estimate(cx, cs, r, lam)
    rep.kv("content, flux ratio taken as 1 (ug/g)", w_plain, ".3f")
    rep.kv("content, flux ratio 1.03 (ug/g)", w, ".3f")
    rep.kv("true content (ug/g)", r["true_mn_ug_per_g"], ".3f")
    ux, us = 1 / math.sqrt(cx), 1 / math.sqrt(cs)
    u = math.sqrt(ux ** 2 + us ** 2 + U_MASS ** 2 + U_FLUX ** 2)
    rep.kv("relative u of the counts: sample %", ux * 100, ".3f")
    rep.kv("  standard %", us * 100, ".3f")
    rep.kv("combined relative u %", u * 100, ".2f")
    rep.kv("combined u (ug/g)", u * w, ".2f")
    rep.save("companion/ch31/expected/we1_relative.txt")


if __name__ == "__main__":
    main()
