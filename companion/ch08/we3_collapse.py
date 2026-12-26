"""WE 8-3 (N): collapsing fine-group constants to two groups.

Toy library: the fine groups of the HRR-like mixture (finegroup.py). Two
groups split at 0.625 eV. Weighting: (a) the mixture's own fine-group flux,
(b) 1/E BETWEEN the fine groups only: each of the 33 fast groups gets the weight
of its lethargy width, but inside each of them the constants keep the mixture's own
spectrum, so the self-shielding of the resonances stays; (c) a TRUE 1/E spectrum,
also inside the fine groups (flux per unit lethargy flat in every one of the 76 000
ultra-fine bins), so that the flux does not fall inside the resonances either.
Checks: k-infinity and reaction rates are preserved by (a), not by (b) or (c).
Comparison: the published EIR two-group constants of the fresh LEU cell of
the IAEA benchmark (hrr_xs2g, Ch 10), which include heterogeneity.
"""
from __future__ import annotations

import numpy as np

import finegroup as fgm
from common import data, model, nu_bar
from homayoun.report import Report


def flat_inside(fg):
    """Fine groups with the flux per unit lethargy flat inside each of them."""
    sp, gob, G = fg["sp"], fg["gob"], fg["G"] - 1
    du = sp["du"]
    out = dict(fg)
    one = np.bincount(gob, weights=du, minlength=G)

    def avg(x):
        return np.bincount(gob, weights=x * du, minlength=G) / one

    def put(key, x):
        return np.append(x, fg[key][-1])                 # the thermal group stays

    tr = sum(s * (1.0 - model.mu0_lab(A)) for A, s in sp["sc"]) + sp["sig_a"]
    M = model.transfer_matrix(sp["u"], sp["sc"], [s * du for _, s in sp["sc"]], gob, G)
    S = np.zeros((G + 1, G + 1))
    S[:G, :G + 1] = M / one[:, None]
    sa = avg(sp["sig_a"])
    out.update(phi=np.append(one, fg["phi"][-1]), sig_a=put("sig_a", sa), S=S,
               nu_sig_f=put("nu_sig_f", nu_bar() * avg(sp["sig_f"])),
               sig_t=put("sig_t", sa + S[:G].sum(1)),
               sig_tr=put("sig_tr", avg(tr)), inv_tr=put("inv_tr", avg(1.0 / tr)))
    return out


def true_1e(fg):
    """Two-group constants with a true 1/E spectrum in the fast group."""
    f = flat_inside(fg)
    return fgm.collapse_all(f, fgm.broad_map(fg["edges"], [2.0e7, 0.625]))


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    from common import mixture
    fg = fgm.build(mixture(), T)
    groups = fgm.broad_map(fg["edges"], [2.0e7, 0.625])
    true = fgm.collapse_all(fg, groups)
    # 1/E weighting in the fast group: weight proportional to the group's
    # lethargy width, scaled to the same fast flux
    du = np.log(fg["edges"][:-1] / fg["edges"][1:])
    w = fg["phi"].copy()
    fast = groups[0]
    w[fast] = du[fast] / du[fast].sum() * fg["phi"][fast].sum()
    flat = fgm.collapse_all(fg, groups, weights=w)
    k_t, phi_t = fgm.k_of(true)
    k_f, phi_f = fgm.k_of(flat)
    rate_fine = float(np.dot(fg["sig_a"][fast], fg["phi"][fast]))
    rate_2g = true["sig_a"][0] * true["flux"][0]
    return fg, true, flat, k_t, k_f, rate_fine, rate_2g
# [end: solve]


def bench():
    v = data.reg("hrr_xs2g.fuel_leu_bu0")
    keys = ["D1", "D2", "Sa1", "Sa2", "nuSf1", "nuSf2", "S12", "kinf"]
    return dict(zip(keys, v))


def main():
    fg, true, flat, k_t, k_f, rate_fine, rate_2g = solve()
    full = true_1e(fg)
    k_e = fgm.k_of(full)[0]
    b = bench()
    r = Report()
    r.kv("fine groups (incl. thermal)", fg["G"], "d")
    r.kv("k-inf, ultra-fine direct", fg["k_direct"], ".6f")
    r.kv("k-inf, two groups, true weights", k_t, ".6f")
    r.kv("k-inf, two groups, 1/E between groups", k_f, ".6f")
    r.kv("k-inf, two groups, true 1/E", k_e, ".6f")
    r.kv("fast absorption rate, fine sum", rate_fine, ".6e")
    r.kv("fast absorption rate, 2-group", rate_2g, ".6e")
    r.line()
    sets = (true, flat, full)
    rows = [["Sigma_a1", *[c["sig_a"][0] for c in sets], b["Sa1"]],
            ["nuSigma_f1", *[c["nu_sig_f"][0] for c in sets], b["nuSf1"]],
            ["Sigma_1->2", *[c["S"][0, 1] for c in sets], b["S12"]],
            ["Sigma_a2", *[c["sig_a"][1] for c in sets], b["Sa2"]],
            ["nuSigma_f2", *[c["nu_sig_f"][1] for c in sets], b["nuSf2"]],
            ["D1 = 1/(3 Str)", *[1 / (3 * c["sig_tr"][0]) for c in sets], b["D1"]],
            ["D1 = <1/(3 Str)>", *[c["inv_tr"][0] / 3 for c in sets], b["D1"]],
            ["k-inf", k_t, k_f, k_e, b["kinf"]]]
    r.line("Two-group constants (1/cm, D in cm); EIR = IAEA benchmark LEU cell")
    r.table(["constant", "true phi", "1/E between", "true 1/E", "EIR"], rows,
            ["s", ".5g", ".5g", ".5g", ".5g"])
    r.line()
    r.line("change against the mixture's own spectrum, %")
    r.table(["constant", "1/E between", "true 1/E"],
            [[x[0], 100 * (x[2] / x[1] - 1), 100 * (x[3] / x[1] - 1)] for x in rows],
            ["s", "+.1f", "+.1f"])
    r.kv("k error, 1/E between groups", k_f - k_t, "+.5f")
    r.kv("k error, true 1/E", k_e - k_t, "+.5f")
    r.save("companion/ch08/expected/we3_collapse.txt")


if __name__ == "__main__":
    main()
