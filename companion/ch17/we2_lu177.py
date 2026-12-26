"""WE 17-2 (N): propagating cross-section and flux uncertainty to the
Lu-177 activity made in the HRR flux trap: rate per atom, two-
member Bateman with target burn-up, sensitivities, sandwich and sampling.

Inputs: Lu-176 sigma_0 and I_0 (Atlas, Appendix C), Westcott g at 38 C
(Ch 6, WE 6-3), phi_th as the mean over the trap (Chapter 10's hand-over,
read by name), f (A-100), irradiation time. The capture in Lu-177 is
neglected here; lessons_puzzle.py corrects it.
Output: expected/we2_lu177.txt."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model
from homayoun import data
from homayoun.report import Report
from lessons_bc import lu_g

AV = 6.02214076e23


def inputs():
    lu = c.R("ch17.lu177")
    n = data.nuclear()["neutron_xs"]["nuclides"]["Lu-176"]
    x = {"phi": c.trap_mean_flux(), "f": c.R("spectra06.f_ratio")[0],
         "g": lu_g(), "s0": n["sigma_g"]["value"], "i0": n["I_g"]["value"]}
    u = {"phi": lu["phi_rel_unc"], "f": lu["f_rel_unc"], "g": lu["g_rel_unc"],
         "s0": n["sigma_g"]["unc"] / n["sigma_g"]["value"],
         "i0": n["I_g"]["unc"] / n["I_g"]["value"]}
    lam = math.log(2) / data.half_life("Lu-177", "s")
    t = lu["t_irr_d"] * 86400.0
    m176 = 175.9426917 if "Lu-176" not in data.nuclear()["mass_excess"] else \
        176 + data.mass_excess("Lu-176") / 931.49410242  # MeV per u
    atoms = lu["mass_mg"] * 1e-3 / m176 * AV
    return x, u, lam, t, atoms, lu["r_phi_f"]


def skew(a) -> float:
    a = np.asarray(a, float)
    return float(((a - a.mean()) ** 3).mean() / a.std() ** 3)


def activity(x, lam, t, atoms):
    w = model.lu_rate(x["phi"], x["g"], x["s0"], x["i0"], x["f"])
    return lam * atoms * model.lu177_per_atom(w, lam, t), w


# [start: solve]
def solve():
    x, u, lam, t, atoms, rpf = inputs()
    A0, w0 = activity(x, lam, t, atoms)
    keys = list(x)
    S = []
    for k in keys:                     # central differences, +-1 %
        xp, xm = dict(x), dict(x)
        xp[k] *= 1.01
        xm[k] *= 0.99
        Ap = activity(xp, lam, t, atoms)[0]
        Am = activity(xm, lam, t, atoms)[0]
        S.append((Ap - Am) / (0.02 * A0))
    S = np.array(S)
    P = np.eye(len(keys))
    i, j = keys.index("phi"), keys.index("f")
    P[i, j] = P[j, i] = rpf
    C = model.cov_from_sd_corr([u[k] for k in keys], P)
    rng = np.random.default_rng(c.R("ch17.sampling")["seed"])
    F = model.sample_lognormal_factors(C, c.R("ch17.sampling")["n_big"], rng)
    As = np.array([activity({k: x[k] * f[q] for q, k in enumerate(keys)},
                            lam, t, atoms)[0] for f in F])
    return x, u, lam, t, atoms, A0, w0, keys, S, C, As
# [end: solve]


def main():
    x, u, lam, t, atoms, A0, w0, keys, S, C, As = solve()
    r = Report()
    r.line("inputs (relative 1 sd in the last column):")
    r.table(["input", "value", "u %"],
            [["phi_th trap mean (1/cm2/s)", f"{x['phi']:.3e}", 100 * u["phi"]],
             ["f (thermal/epithermal)", f"{x['f']:g}", 100 * u["f"]],
             ["g(38 C) Lu-176", f"{x['g']:.4f}", 100 * u["g"]],
             ["sigma_0 Lu-176 (b)", f"{x['s0']:g}", 100 * u["s0"]],
             ["I_0 Lu-176 (b)", f"{x['i0']:g}", 100 * u["i0"]]],
            ["s", "s", ".2f"])
    r.kv("capture rate per Lu-176 atom (1/s)", w0, ".4e")
    r.kv("epithermal share of the rate", x["i0"] / x["f"] / (x["g"] * x["s0"] + x["i0"] / x["f"]), ".4f")
    r.kv("lambda Lu-177 (1/s), t_irr (s)", f"{lam:.4e}  {t:.0f}")
    r.kv("Lu-176 atoms in 1 mg", atoms, ".4e")
    r.kv("Lu-177 per initial Lu-176 atom", model.lu177_per_atom(w0, lam, t), ".4f")
    r.kv("A_EOB per mg Lu-176 (TBq)", A0 / 1e12, ".4f")
    r.kv("Lu-176 left at EOB", math.exp(-w0 * t), ".4f")
    r.line()
    r.line("sensitivities S = (dA/A)/(dx/x) and the sandwich:")
    r.table(["input", "S", "u %", "S u %"],
            [[k, S[q], 100 * u[k], 100 * S[q] * u[k]] for q, k in enumerate(keys)],
            ["s", "+.4f", ".2f", "+.3f"])
    us = math.sqrt(model.sandwich(S, C))
    r.kv("u(A_EOB) sandwich (%)", 100 * us, ".3f")
    r.kv("S(A; rate) closed form", model.lu177_dlnA_dlnr(w0, lam, t), ".4f")
    st = model.sample_stats(As)
    r.line()
    r.line(f"sampling, {len(As)} lognormal samples:")
    r.kv("mean A_EOB (TBq/mg), shift (%)",
         f"{st['mean'] / 1e12:.4f}  {100 * (st['mean'] / A0 - 1):+.3f}")
    r.kv("sd (%), se of sd (%)", f"{100 * st['sd'] / A0:.3f}  {100 * st['se_sd'] / A0:.3f}")
    p = np.percentile(As, [5, 50, 95]) / 1e12
    r.kv("P5, P50, P95 (TBq/mg)", f"{p[0]:.4f}  {p[1]:.4f}  {p[2]:.4f}")
    r.kv("P95 - P50, P50 - P5 (TBq/mg)", f"{p[2] - p[1]:.4f}  {p[1] - p[0]:.4f}")
    r.kv("skewness of A (lognormal inputs)", skew(As), "+.3f")
    # where the tail comes from: the same inputs as normal factors
    rng = np.random.default_rng(c.R("ch17.sampling")["seed"])
    Fn = model.sample_normal(np.ones(len(keys)), C, len(As), rng)
    An = np.array([activity({k: x[k] * f[q] for q, k in enumerate(keys)},
                            lam, t, atoms)[0] for f in Fn])
    pn = np.percentile(An, [5, 50, 95]) / 1e12
    r.line("the same inputs as normal (not lognormal) factors:")
    r.kv("P95 - P50, P50 - P5 (TBq/mg)", f"{pn[2] - pn[1]:.4f}  {pn[1] - pn[0]:.4f}")
    r.kv("skewness of A (normal inputs)", skew(An), "+.3f")
    r.kv("mean shift (%) (normal inputs)", 100 * (An.mean() / A0 - 1), "+.3f")
    e = 1.0 + u["phi"] ** 2            # exp(s^2) of the lognormal flux factor
    r.kv("skewness of the lognormal flux factor", (e + 2) * math.sqrt(e - 1), "+.3f")
    r.kv("without the flux term: u (%)",
         100 * math.sqrt(model.sandwich(np.delete(S, 0), np.delete(np.delete(C, 0, 0), 0, 1))),
         ".3f")
    r.save("companion/ch17/expected/we2_lu177.txt")


if __name__ == "__main__":
    main()
