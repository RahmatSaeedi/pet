"""Lesson sec-ch18-e-unfold: spectrum unfolding as a linear problem
(eq-ch18-unfold), an ill-conditioned 2x2 pair (Au and Co bare), weighted
least squares (eq-ch18-wls) and least squares with a prior (eq-ch18-prior)
for the three-component in-core spectrum (phi_th, phi_epi, phi_f).

    python companion/ch18/l_unfold.py
"""
import numpy as np

from common import Report, data, i0, model, position, save, sigma0, t18

B = 1e-24      # barn in cm2
MB = 1e-27     # millibarn in cm2
NAMES = ["phi_th", "phi_epi", "phi_f"]


def response():
    """Rows: reactions of A-352; columns: phi_th, phi_epi, phi_f (cm2)."""
    sacs = data.nuclear()["dosimetry_ch18"]["sacs_u235_mb"]
    au, co = ("Au-197", "Co-59")
    rows = [[sigma0(au) * B, i0(au) * B, 0.0], [0.0, i0(au) * B, 0.0],
            [sigma0(co) * B, i0(co) * B, 0.0], [0.0, i0(co) * B, 0.0]]
    for key in ("In-115(n,n')In-115m", "Ni-58(n,p)Co-58", "Al-27(n,a)Na-24"):
        rows.append([0.0, 0.0, float(sacs[key]["value"]) * MB])
    return np.array(rows)


def truth():
    phi_th, f = position("in-core")
    return np.array([phi_th, phi_th / f, float(t18("unfolding")["phi_fast_true"])])


def measured(a, phi, rel, seed):
    rng = np.random.default_rng(seed)
    r0 = a @ phi
    return r0 * (1 + rel * rng.standard_normal(len(r0))), r0


def main() -> None:
    rep = Report()
    u = t18("unfolding")
    a = response()
    phi = truth()
    rel = u["rate_rel_unc"]
    r, r0 = measured(a, phi, rel, u["seed"])
    rep.line("True three-component in-core spectrum (teaching):")
    for n, v in zip(NAMES, phi):
        rep.kv(n, v, ".4e", "1/(cm2 s)")
    rep.table(["reaction", "A_th cm2", "A_epi cm2", "A_f cm2", "r true", "r meas"],
              [[nm, *row, t, m] for nm, row, t, m in zip(u["foils"], a, r0, r)],
              ["s", ".3e", ".3e", ".3e", ".4e", ".4e"])
    rep.line()

    # 1. ill-conditioned pair: Au bare and Co bare only, two unknowns
    a2 = a[[0, 2], :2]
    s2 = np.diag(phi[:2])                     # scale columns by typical flux
    rep.line("Au bare + Co bare only (2 x 2, phi_th and phi_epi)")
    rep.kv("determinant (b^2)", np.linalg.det(a2 / B), ".1f")
    rep.kv("condition number, scaled matrix", model.condition_number(a2 @ s2), ".2f")
    exact = np.linalg.solve(a2, r0[[0, 2]])
    noisy = np.linalg.solve(a2, r0[[0, 2]] * np.array([1.0, 1.03]))
    rep.kv("solution from true rates phi_th", exact[0], ".4e")
    rep.kv("  phi_epi", exact[1], ".4e")
    rep.kv("Co rate +3 %: phi_th", noisy[0], ".4e")
    rep.kv("  phi_epi", noisy[1], ".4e")
    rep.kv("relative change phi_th", (noisy[0] / exact[0] - 1) * 100, ".2f", "%")
    rep.kv("relative change phi_epi", (noisy[1] / exact[1] - 1) * 100, ".2f", "%")
    a2b = a[[0, 1], :2]
    rep.kv("Au bare + Au Cd: condition number", model.condition_number(a2b @ s2), ".2f")
    rep.line()

    # 1b. three foils that each tell something new: Au bare, Au Cd, Ni(n,p)
    sel3 = [0, 1, 5]
    hand = np.linalg.solve(a[sel3], r[sel3])
    rep.line("Au bare + Au Cd + Ni(n,p), measured rates, exact 3 x 3 (by hand in the lesson)")
    rep.table(["component", "true", "3 foils", "3 foils/true"],
              [[n, t, e, e / t] for n, t, e in zip(NAMES, phi, hand)],
              ["s", ".4e", ".4e", ".4f"])
    rep.kv("measured / true rate: Au bare, Au Cd",
           f"{r[0] / r0[0]:.4f}, {r[1] / r0[1]:.4f}")
    rep.line()

    # 2. weighted least squares with all seven rates (over-determined)
    v_r = np.diag((rel * r) ** 2)
    w = np.linalg.inv(v_r)
    m = a.T @ w @ a
    phi_wls = np.linalg.solve(m, a.T @ w @ r)
    cov = np.linalg.inv(m)
    rep.line("Weighted least squares, 7 rates, no prior (eq-ch18-wls)")
    rep.table(["component", "true", "WLS", "u_rel %", "WLS/true"],
              [[n, t, e, np.sqrt(cov[i, i]) / e * 100, e / t]
               for i, (n, t, e) in enumerate(zip(NAMES, phi, phi_wls))],
              ["s", ".4e", ".4e", ".2f", ".4f"])
    rep.line()

    # 3. under-determined: Au bare + Ni only, with the prior (eq-ch18-prior)
    phi0 = phi * np.array(u["prior_scale"])
    v0 = np.diag((u["prior_rel_unc"] * phi0) ** 2)
    sel = [0, 5]
    post, vp = model.unfold_wls(a[sel], r[sel], v_r[np.ix_(sel, sel)], phi0, v0)
    rep.line("Under-determined: Au bare + Ni(n,p) only, prior 50 % (eq-ch18-prior)")
    rows = []
    for i, n in enumerate(NAMES):
        rows.append([n, phi[i], phi0[i], post[i], np.sqrt(vp[i, i]) / post[i] * 100])
    rep.table(["component", "true", "prior", "posterior", "u_rel %"], rows,
              ["s", ".4e", ".4e", ".4e", ".1f"])
    c = vp[0, 1] / np.sqrt(vp[0, 0] * vp[1, 1])
    rep.kv("posterior correlation th-epi", c, ".3f")
    comb = a[0, :2] @ post[:2]
    rep.kv("Au bare rate rebuilt / measured", comb / r[0], ".4f")
    rep.line()

    # 4. full set with the prior
    post7, vp7 = model.unfold_wls(a, r, v_r, phi0, v0)
    rep.line("All 7 rates with the same prior")
    rep.table(["component", "posterior", "u_rel %", "post/true"],
              [[n, post7[i], np.sqrt(vp7[i, i]) / post7[i] * 100, post7[i] / phi[i]]
               for i, n in enumerate(NAMES)], ["s", ".4e", ".2f", ".4f"])
    save(rep, "l_unfold")


if __name__ == "__main__":
    main()
