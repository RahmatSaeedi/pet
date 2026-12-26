"""WE 6-8 (M): flux ratio f, thermal and epithermal flux from a synthetic
bare / Cd-covered measurement with Au and Co monitors (A-105), with a Monte
Carlo propagation of the counting and data uncertainties."""
from __future__ import annotations

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report


# [start: solve]
def data_with_unc(nuc, q):
    e = inp.xs_entry(nuc, q)
    unc = e.get("unc")
    rel = (float(unc) / float(e["value"]) if unc is not None
           else float(inp.reg("cdratio06.data_unc_rel")))
    return float(e["value"]), rel


def point_estimates():
    rcd = {"Au-197": inp.reg("cdratio06.meas_rcd_au"),
           "Co-59": inp.reg("cdratio06.meas_rcd_co")}
    out = {}
    for n, r in rcd.items():
        s0, _ = data_with_unc(n, "sigma_g")
        i0, _ = data_with_unc(n, "I_g")
        out[n] = m.f_from_cd_ratio(r, i0 / s0)
    rb = inp.reg("cdratio06.meas_rate_bare_au")
    s0, _ = data_with_unc("Au-197", "sigma_g")
    i0, _ = data_with_unc("Au-197", "I_g")
    phi_e = rb / (rcd["Au-197"] * i0 * m.BARN)
    phi_th = (rb - i0 * m.BARN * phi_e) / (s0 * m.BARN)
    return rcd, out, phi_th, phi_e


def monte_carlo():
    rng = np.random.default_rng(int(inp.reg("slowing06.mc_seed")))
    n = int(inp.reg("cdratio06.mc_samples"))
    u = float(inp.reg("cdratio06.meas_rel_unc"))
    res = {}
    for nuc, key in [("Au-197", "meas_rcd_au"), ("Co-59", "meas_rcd_co")]:
        r = inp.reg(f"cdratio06.{key}")
        s0, us = data_with_unc(nuc, "sigma_g")
        i0, ui = data_with_unc(nuc, "I_g")
        bare = rng.normal(1.0, u, n)
        cov = rng.normal(1.0, u, n) / r
        q = i0 * rng.normal(1.0, ui, n) / (s0 * rng.normal(1.0, us, n))
        f = (bare / cov - 1.0) * q
        res[nuc] = (f.mean(), f.std(ddof=1), ui)
    return n, res
# [end: solve]


def main():
    rcd, f, phi_th, phi_e = point_estimates()
    n, mc = monte_carlo()
    pos = inp.position(inp.reg("cdratio06.meas_position"))
    r = Report()
    r.line("Synthetic in-core measurement (A-105); Hogdahl convention, F_Cd = 1")
    r.line()
    r.table(["monitor", "R_Cd", "f point", "f MC mean", "sd", "rel sd %",
             "I0 rel unc %"],
            [[k, rcd[k], f[k], mc[k][0], mc[k][1], 100 * mc[k][1] / mc[k][0],
              100 * mc[k][2]] for k in rcd],
            ["s", ".3f", ".2f", ".2f", ".2f", ".1f", ".1f"])
    r.line(f"{n} samples; counting uncertainty "
           f"{100 * inp.reg('cdratio06.meas_rel_unc'):.0f} % per foil")
    w = {k: 1 / mc[k][1] ** 2 for k in mc}
    fw = sum(mc[k][0] * w[k] for k in mc) / sum(w.values())
    r.line()
    r.kv("weighted mean f", fw, ".2f")
    r.kv("its standard deviation", (1 / sum(w.values())) ** 0.5, ".2f")
    r.kv("phi_epi from bare + Cd Au", phi_e, ".3e", "n/(cm2 s)")
    r.kv("phi_th from bare + Cd Au", phi_th, ".3e", "n/(cm2 s)")
    r.kv("teaching value of f at this position", pos["f"], ".1f")
    r.kv("teaching value of phi_th", pos["phi_th"], ".3e", "n/(cm2 s)")
    r.save("companion/ch06/expected/we8_cd_measurement.txt")


if __name__ == "__main__":
    main()
