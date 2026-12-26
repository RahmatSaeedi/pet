"""WE 14-1 (A): equilibrium xenon worth of the HRR at the ANL BOL
core-average thermal-group flux, in pcm and in dollars of the ANL data set,
with a Monte Carlo uncertainty (A-268: flux 10 %, nu 0.5 %) plus the data
uncertainties of sigma_X (Atlas), the cumulative Xe-135 yield (ENDF/B-VIII.0)
and a first-order (linear) propagation for the hand check.

Writes expected/we1_xenon.txt.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import data, model
from homayoun.report import Report

import lib_de

PCM = lib_de.PCM


# [start: solve]
def solve():
    inp = lib_de.xe_inputs("bol")
    beta = float(data.reg("hrr.beta_eff"))
    r = inp["phi"] / inp["phiX"]
    rho = model.worth_equilibrium(inp["g"], inp["nu"], inp["phi"], inp["phiX"])
    mc = c.reg14("xe_mc")
    sx = c.XS["Xe-135"]["sigma_g"]
    u_sig = sx["unc"] / sx["value"]
    u_g = c.FY["U-235"]["Xe-135"]["cum_unc"] / c.FY["U-235"]["Xe-135"]["cum"]
    u_phi, u_nu = mc["phi_rel_unc"], mc["nu_rel_unc"]
    # linear propagation:
    # d ln|rho| = d ln g - d ln nu + (1 - s) d ln(sigma phi)
    s = r / (1.0 + r)
    lin = math.sqrt(u_g ** 2 + u_nu ** 2
                    + (1 - s) ** 2 * (u_sig ** 2 + u_phi ** 2))
    rng = np.random.default_rng(mc["seed"])
    n = mc["samples"]
    g = inp["g"] * (1 + u_g * rng.standard_normal(n))
    nu = inp["nu"] * (1 + u_nu * rng.standard_normal(n))
    sig = inp["sx"] * (1 + u_sig * rng.standard_normal(n))
    phi = inp["phi"] * (1 + u_phi * rng.standard_normal(n))
    rr = sig * phi / inp["lamX"]
    rho_mc = -(g / nu) * rr / (1 + rr)
    return dict(inp=inp, beta=beta, r=r, s=s, rho=rho, u=(u_g, u_nu, u_sig,
                u_phi), lin=lin, mc=rho_mc)
# [end: solve]


def main():
    d = solve()
    inp = d["inp"]
    r = Report()
    r.line("WE 14-1: equilibrium xenon worth, HRR LEU core at BOL")
    r.kv("sigma_X (thermal group)", inp["sx"] / model.BARN, ".4e", "b")
    r.kv("lambda_X", inp["lamX"], ".4e", "1/s")
    r.kv("phi_X", inp["phiX"], ".4e", "n/(cm2 s)")
    r.kv("phi (ANL BOL core average)", inp["phi"], ".4e", "n/(cm2 s)")
    r.kv("r_X = phi/phi_X, s_X = r_X/(1+r_X)", f"{d['r']:.4f}, {d['s']:.4f}")
    r.kv("gamma/nu", inp["g"] / inp["nu"], ".5f")
    r.kv("rho_X", d["rho"] * PCM, ".1f", "pcm")
    r.kv("rho_X / beta_eff (ANL LEU)", d["rho"] / d["beta"], ".3f", "$")
    r.line()
    r.line("Uncertainty (1 sigma, relative)")
    ug, un, us, up = d["u"]
    r.kv("cum Xe-135 yield (ENDF/B-VIII.0)", ug, ".4f")
    r.kv("nu-bar (teaching)", un, ".4f")
    r.kv("sigma_X (Atlas via PM2012)", us, ".4f")
    r.kv("phi (teaching)", up, ".4f")
    r.kv("sensitivity to sigma, phi: 1 - s_X", 1 - d["s"], ".4f")
    r.kv("linear propagation", d["lin"], ".4f")
    r.kv("  in pcm", abs(d["rho"]) * d["lin"] * PCM, ".1f", "pcm")
    mc = d["mc"] * PCM
    r.kv("Monte Carlo mean, std", f"{mc.mean():.1f}, {mc.std(ddof=1):.1f}",
         "", "pcm")
    r.kv("Monte Carlo 5 %, 95 %", f"{np.percentile(mc, 5):.1f}, "
         f"{np.percentile(mc, 95):.1f}", "", "pcm")
    r.kv("samples, seed", f"{len(mc)}, {c.reg14('xe_mc')['seed']}")
    r.save("companion/ch14/expected/we1_xenon.txt")


if __name__ == "__main__":
    main()
