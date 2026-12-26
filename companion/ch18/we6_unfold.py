"""WE 18-6: unfolding the three-component in-core spectrum from five foils
(Au bare, Au Cd, Co bare, In(n,n'), Ni(n,p)) with a prior (eq-ch18-prior):
posterior and uncertainties, chi-square per degree of freedom, the value of
each foil (leave one out) and an over-confident wrong prior.

    python companion/ch18/we6_unfold.py
"""
import numpy as np

from common import Report, model, save, t18
import l_unfold

FIVE = [0, 1, 2, 4, 5]


def solve(a, r, v_r, phi0, v0):
    post, vp = model.unfold_wls(a, r, v_r, phi0, v0)
    return post, np.sqrt(np.diag(vp))


def main() -> None:
    rep = Report()
    u = t18("unfolding")
    a_all = l_unfold.response()
    phi = l_unfold.truth()
    r_all, _ = l_unfold.measured(a_all, phi, u["rate_rel_unc"], u["seed"])
    a, r = a_all[FIVE], r_all[FIVE]
    names = [u["foils"][i] for i in FIVE]
    v_r = np.diag((u["rate_rel_unc"] * r) ** 2)
    phi0 = phi * np.array(u["prior_scale"])
    v0 = np.diag((u["prior_rel_unc"] * phi0) ** 2)
    rep.line("Five measured rates and the response rows (cm2)")
    rep.table(["foil", "rate 1/s", "A_th", "A_epi", "A_f"],
              [[n, r[k], *a[k]] for k, n in enumerate(names)],
              ["s", ".5e", ".4e", ".4e", ".4e"])
    rep.line()
    rep.line("Five foils, prior scaled (1.3, 0.7, 1.5) x true with 50 % (A-352)")
    post, sd = solve(a, r, v_r, phi0, v0)
    rep.table(["component", "true", "prior", "posterior", "u_rel %", "post/true"],
              [[n, phi[i], phi0[i], post[i], sd[i] / post[i] * 100, post[i] / phi[i]]
               for i, n in enumerate(l_unfold.NAMES)],
              ["s", ".4e", ".4e", ".4e", ".2f", ".4f"])
    res = (r - a @ post) / (u["rate_rel_unc"] * r)
    chi2 = float(res @ res)
    rep.kv("chi-square of the rates", chi2, ".3f")
    rep.kv("degrees of freedom (5 rates - 3 unknowns)", 2, "d")
    pr = (post - phi0) / np.sqrt(np.diag(v0))
    rep.kv("chi-square of the prior terms", float(pr @ pr), ".3f")
    rep.kv("total chi-square (rates + prior), 8 - 3 = 5 dof", chi2 + float(pr @ pr), ".2f")
    rep.table(["foil", "normalised residual"], [[n, x] for n, x in zip(names, res)],
              ["s", "+.3f"])
    rep.line()
    rep.line("Leave one foil out: relative uncertainty of each component (%)")
    rows = []
    for k in range(len(FIVE)):
        keep = [j for j in range(len(FIVE)) if j != k]
        p, s = solve(a[keep], r[keep], v_r[np.ix_(keep, keep)], phi0, v0)
        rows.append([names[k], *(s / p * 100)])
    rep.table(["foil removed", "phi_th", "phi_epi", "phi_f"], rows,
              ["s", ".1f", ".1f", ".1f"])
    rep.line()
    v0_tight = np.diag((0.05 * phi0) ** 2)
    p2, s2 = solve(a, r, v_r, phi0, v0_tight)
    rep.line("Same wrong prior stated with 5 % uncertainty (over-confident)")
    rep.table(["component", "posterior", "u_rel %", "post/true"],
              [[n, p2[i], s2[i] / p2[i] * 100, p2[i] / phi[i]]
               for i, n in enumerate(l_unfold.NAMES)], ["s", ".4e", ".2f", ".4f"])
    res2 = (r - a @ p2) / (u["rate_rel_unc"] * r)
    rep.kv("chi-square of the rates", float(res2 @ res2), ".1f")
    pr2 = (p2 - phi0) / np.sqrt(np.diag(v0_tight))
    rep.kv("chi-square of the prior terms", float(pr2 @ pr2), ".1f")
    rep.kv("total chi-square (rates + prior), 5 dof", float(res2 @ res2) + float(pr2 @ pr2), ".1f")
    save(rep, "we6_unfold")


if __name__ == "__main__":
    main()
