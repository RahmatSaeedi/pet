"""Lesson sec-ch18-e-selection: monitor reactions side by side at the in-core
teaching position: response, product half-life, activity per mg of target
nuclide after a 1 h irradiation and peak count rate after 1 h of decay
(eq-ch18-merit).

    python companion/ch18/l_selection.py
"""
import math

import numpy as np

from common import (NA, Report, csv, data, gamma_line, i0, lam, mass_u, model, position,
                    save, sigma0, t18)


def main() -> None:
    rep = Report()
    phi_th, f = position("in-core")
    phi_epi = phi_th / f
    phi_fast = float(t18("unfolding")["phi_fast_true"])
    dos = data.nuclear()["dosimetry_ch18"]
    sacs = dos["sacs_u235_mb"]
    t_irr, t_d, eps = 3600.0, 3600.0, float(t18("gold_foils")["eps_peak_412"])
    rep.line("In-core teaching position: phi_th %.2e, f %.1f, phi_epi %.3e," % (phi_th, f, phi_epi))
    rep.line("fission-spectrum component phi_f %.1e n/(cm2 s) (teaching)" % phi_fast)
    rep.line("t_irr = 1 h, decay 1 h, peak efficiency %.4f (all illustrative)" % eps)
    in_m = dos["in115_to_in116m"]
    cases = [
        ("Au-197(n,g)", "Au-197", "Au-198", 411.8, sigma0("Au-197"), i0("Au-197"), None),
        ("Co-59(n,g)", "Co-59", "Co-60", 1332.5, sigma0("Co-59"), i0("Co-59"), None),
        ("Mn-55(n,g)", "Mn-55", "Mn-56", 846.8, sigma0("Mn-55"), i0("Mn-55"), None),
        ("In-115(n,g)m", "In-115", "In-116m", 1293.6, float(in_m["sigma0_b"]["value"]),
         float(in_m["I0_b"]["value"]), None),
        ("Dy-164(n,g)", "Dy-164", "Dy-165", 94.7, sigma0("Dy-164"), i0("Dy-164"), None),
        ("Ni-58(n,p)", "Ni-58", "Co-58", 810.8, 0, 0, "Ni-58(n,p)Co-58"),
        ("Fe-54(n,p)", "Fe-54", "Mn-54", 834.8, 0, 0, "Fe-54(n,p)Mn-54"),
        ("In-115(n,n')", "In-115", "In-115m", 336.2, 0, 0, "In-115(n,n')In-115m"),
        ("Al-27(n,a)", "Al-27", "Na-24", 1368.6, 0, 0, "Al-27(n,a)Na-24"),
    ]
    rows = []
    for name, tgt, prod, eg, s0, ri, key in cases:
        if key is None:
            r = s0 * 1e-24 * phi_th + ri * 1e-24 * phi_epi
            resp = f"Q0 {ri / s0:.2f}"
        else:
            r = float(sacs[key]["value"]) * 1e-27 * phi_fast
            resp = f"E50 {float(sacs[key]['E50_MeV']):.2f}"
        n_mg = 1e-3 / mass_u(tgt) * NA
        lm = lam(prod)
        fs, fd, _ = model.factors(lm, t_irr, t_d, 1.0)
        a_eob = n_mg * r * fs
        ig, _ = gamma_line(prod, eg)
        cps = a_eob * fd * ig * eps
        t_half = data.half_life(prod, "h")
        rows.append([name, resp, r, t_half, a_eob, cps])
    rep.table(["reaction", "response", "r 1/s", "T1/2 h", "A_EOB Bq/mg", "peak cps"],
              rows, ["s", "s", ".3e", ".4g", ".3e", ".3g"])
    rep.line("A_EOB per mg of the target nuclide; peak cps after 1 h of decay")
    rep.line()
    # best product half-life for given t_irr and t_d (eq-ch18-best)
    rep.line("Best product half-life T* = t_irr ln2 / ln(1 + t_irr/t_d)")
    best = []
    for ti, td in ((3600.0, 3600.0), (600.0, 7200.0), (86400.0, 86400.0),
                   (600.0, 600.0), (3600.0, 60.0)):
        lam_b = math.log(1 + ti / td) / ti
        t_star = math.log(2) / lam_b
        g_max = (1 - math.exp(-lam_b * ti)) * math.exp(-lam_b * td)
        best.append([ti / 60, td / 60, t_star / 60, g_max])
    rep.table(["t_irr min", "t_d min", "T* min", "max F_s F_d"], best,
              [".0f", ".0f", ".1f", ".4f"])
    rep.line()
    rep.line("F_s F_d of each product for t_irr = t_d = 1 h (optimum 0.2500)")
    prods = [("Au-198", "Au-198"), ("Co-60", "Co-60"), ("Mn-56", "Mn-56"),
             ("In-116m", "In-116m"), ("Dy-165", "Dy-165"), ("Na-24", "Na-24")]
    prow = []
    for label, nuc in prods:
        lm = lam(nuc)
        fs, fd, _ = model.factors(lm, t_irr, t_d, 1.0)
        prow.append([label, data.half_life(nuc, "h"), fs * fd])
    rep.table(["product", "T1/2 h", "F_s F_d"], prow, ["s", ".4g", ".4e"])
    curve = []
    for lg in np.linspace(-2.0, 4.0, 121):
        th = 10 ** lg                     # half-life in hours
        lm = math.log(2) / (th * 3600)
        curve.append([th, (1 - math.exp(-lm * t_irr)) * math.exp(-lm * t_d)])
    csv("merit", ["T_h", "FsFd"], curve)
    save(rep, "l_selection")


if __name__ == "__main__":
    main()
