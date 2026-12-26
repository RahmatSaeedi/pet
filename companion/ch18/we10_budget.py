"""WE 18-10 (M): full uncertainty budget of phi_th, phi_epi and f from the
bare/Cd gold-foil pair, analytic (GUM, shared inputs as single variables)
and by Monte Carlo (JCGM 101).

    python companion/ch18/we10_budget.py
"""
import numpy as np

from common import Report, save, t18
import lib_dg


def main() -> None:
    rep = Report()
    rec, val, unc, kind = lib_dg.nominal()

    def f(x):
        return lib_dg.pair_model(x, rec)

    nom = f(val)
    rep.line("Foil-pair results (F_Cd = 1, G_th = 1; Hogdahl convention)")
    rep.kv("r_bare", nom["r_bare"], ".5e", "1/s")
    rep.kv("r_cd", nom["r_cd"], ".5e", "1/s")
    rep.kv("phi_th", nom["phi_th"], ".4e", "1/(cm2 s)")
    rep.kv("phi_epi", nom["phi_epi"], ".4e", "1/(cm2 s)")
    rep.kv("f = phi_th/phi_epi", nom["f"], ".3f")
    rep.line()
    table = []
    us = {}
    for key in ("phi_th", "phi_epi", "f"):
        y, uy, rows = lib_dg.gum(f, val, unc, key)
        us[key] = uy / y
        for k, c, cu in rows:
            if key == "phi_th":
                table.append([k, kind[k], unc[k] / abs(val[k]) * 100, abs(cu) / y * 100])
    rep.line("Contributions c_i u_i / phi_th (percent), largest first")
    table.sort(key=lambda r: -r[3])
    rep.table(["input", "type", "u_rel %", "contrib %"], table[:10],
              ["s", "s", ".4f", ".4f"])
    rep.line()
    rep.line("Combined relative standard uncertainties (GUM)")
    for key in ("phi_th", "phi_epi", "f"):
        rep.kv(f"u_rel {key}", us[key] * 100, ".3f", "%")
    rep.line()
    u = t18("foil_uncertainties")
    n = int(u["mc_samples"])
    out = lib_dg.monte_carlo(f, val, unc, n, int(u["seed"]) + 1)
    rep.line(f"Monte Carlo, {n} samples: mean, u_rel and 95 % interval")
    rows = []
    for key in ("phi_th", "phi_epi", "f"):
        a = out[key]
        lo, hi = np.percentile(a, [2.5, 97.5])
        rows.append([key, float(a.mean()), float(a.std() / a.mean() * 100), float(lo), float(hi)])
    rep.table(["quantity", "mean", "u_rel %", "2.5 %", "97.5 %"], rows,
              ["s", ".4e", ".3f", ".4e", ".4e"])
    rep.kv("GUM interval phi_th, k_cov = 2: low", nom["phi_th"] * (1 - 2 * us["phi_th"]), ".4e")
    rep.kv("GUM interval phi_th, k_cov = 2: high", nom["phi_th"] * (1 + 2 * us["phi_th"]), ".4e")
    rep.kv("true phi_th of the synthetic record", rec.phi_th, ".4e")
    save(rep, "we10_budget")


if __name__ == "__main__":
    main()
