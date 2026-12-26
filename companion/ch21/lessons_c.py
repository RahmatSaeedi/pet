"""Lessons 21-c: single-phase convection. Laminar flow between plates
(l_laminar.txt), the Reynolds-Colburn analogy (l_analogy.txt), the
correlations at the mean channel and at the hot spot (l_correlations.txt)
and the limits: transition and entrance (l_limits.txt). Plot data
diagrams/data/ch21-laminar.csv and ch21-correlations.csv.
Teaching results - not design values."""
from __future__ import annotations

import math

import common as c
import model
from common import Report, R, write_csv
from lessons_b import mean_state


def laminar():
    m = mean_state()
    g = m["g"]
    rep = Report()
    rep.line("Laminar flow between two parallel plates (exact solution)")
    rep.kv("Nu, uniform flux both walls, 140/17", model.NU_LAM_UHF_2SIDES, ".4f")
    rep.kv("  same by numerical integration", model.laminar_nu_numeric(), ".4f")
    rep.kv("Nu, one wall heated, 70/13", model.NU_LAM_UHF_1SIDE, ".4f")
    rep.kv("Darcy f Re (parallel plates)", model.F_RE_LAM_PLATES, ".0f")
    k = m["k"]
    h_lam = model.NU_LAM_UHF_2SIDES * k / g["Dh_slit"]
    rep.kv("h laminar, D_h = 2g, k at the mean", h_lam, ".0f", "W/(m2 K)")
    rep.kv("  turbulent h at nominal flow", m["h"], ".0f", "W/(m2 K)")
    rep.kv("  ratio turbulent / laminar", m["h"] / h_lam, ".1f")
    re_c = 2300.0
    v_c = re_c * m["mu"] / (m["rho"] * g["Dh"])
    rep.kv("velocity at Re = 2300 (mean temp.)", v_c, ".3f", "m/s")
    rep.kv("  as a fraction of nominal", v_c / m["v"], ".4f")
    rep.save("companion/ch21/expected/l_laminar.txt")
    rows = []
    for i in range(101):
        s = i / 100
        # temperature (T - T_w) k / (q'' g) = 2 s^3 - s^4 - s  (both walls)
        rows.append([s, model.poiseuille_profile(s, 1.0), -(2 * s ** 3 - s ** 4 - s)])
    write_csv("diagrams/data/ch21-laminar.csv", ["s", "u_over_um", "theta"], rows)


def analogy():
    m = mean_state()
    re, pr = m["re"], m["pr"]
    rep = Report()
    rep.line("Reynolds-Colburn analogy at the mean channel (Re, Pr as l_groups)")
    f1, f2 = model.f_mcadams(re), model.f_blasius(re)
    rep.kv("f = 0.184 Re^-0.2", f1, ".5f")
    rep.kv("f = 0.316 Re^-0.25 (Blasius)", f2, ".5f")
    rep.kv("Petukhov f", model.f_petukhov(re), ".5f")
    rep.kv("Nu analogy, Pr = 1 form (f/8) Re Pr", f1 / 8 * re * pr, ".1f")
    rep.kv("Nu Colburn (f/8) Re Pr^1/3, f 0.184", model.nu_colburn_analogy(re, pr, f1), ".1f")
    rep.kv("Nu Colburn with Blasius f", model.nu_colburn_analogy(re, pr, f2), ".1f")
    rep.kv("Nu Dittus-Boelter 0.023 Re^0.8 Pr^0.4", model.nu_dittus_boelter(re, pr), ".1f")
    rep.kv("Re^0.8", re ** 0.8, ".1f")
    rep.kv("Pr^(1/3), Pr^0.4", pr ** (1 / 3), ".4f")
    rep.kv("  (Pr^0.4 printed)", pr ** 0.4, ".4f")
    rep.save("companion/ch21/expected/l_analogy.txt")


def correlations():
    m = mean_state()
    g = m["g"]
    s = c.reference()
    hot = c.hot_channel(s, n=241)
    mid = len(hot["z"]) // 2
    rep = Report()
    rep.line("Single-phase correlations: mean channel and hot spot (midplane)")
    rows = []
    for name, T, q, Tw_guess in (("mean", m["Tm"], m["q_clad"], None),
                                 ("hot spot", hot["Tb"][mid], hot["q"][mid], None)):
        rho, mu, k, cp = (c.props(T, x) for x in ("rho", "mu", "k", "cp"))
        v = hot["mdot"] / (rho * g["A"]) if name == "hot spot" else m["v"]
        re = model.reynolds(rho, v, g["Dh"], mu)
        pr = model.prandtl(cp, mu, k)
        h_db = c.h_coeff("DB", re, pr, k, g["Dh"])
        h_gn = c.h_coeff("GN", re, pr, k, g["Dh"])
        Tw = T + q / h_db
        for _ in range(40):
            h_st = c.h_coeff("ST", re, pr, k, g["Dh"], mu, c.props(Tw, "mu"))
            Tw = T + q / h_st
        rows.append((name, T, re, pr, q, h_db, h_st, h_gn, Tw, c.props(Tw, "mu"), mu))
    for r_ in rows:
        name, T, re, pr, q, h_db, h_st, h_gn, Tw, muw, mub = r_
        rep.line(f"{name}:")
        rep.kv("  bulk temperature", T, ".2f", "C")
        rep.kv("  Re, Pr", f"{re:.0f}  {pr:.3f}")
        rep.kv("  heat flux through the clad", q / 1e3, ".1f", "kW/m2")
        rep.kv("  h Dittus-Boelter", h_db, ".0f", "W/(m2 K)")
        rep.kv("  h Sieder-Tate", h_st, ".0f", "W/(m2 K)")
        rep.kv("  h Gnielinski", h_gn, ".0f", "W/(m2 K)")
        rep.kv("  wall temperature (Sieder-Tate)", Tw, ".2f", "C")
        rep.kv("  (mu_b/mu_w)^0.14", (mub / muw) ** 0.14, ".4f")
        rep.table(["correlation", "h", "film K", "vs DB"],
                  [["Dittus-Boelter", h_db, q / h_db, 1.0],
                   ["Sieder-Tate", h_st, q / h_st, h_st / h_db],
                   ["Gnielinski", h_gn, q / h_gn, h_gn / h_db]],
                  ["", ".0f", ".2f", ".3f"])
    rep.save("companion/ch21/expected/l_correlations.txt")
    # plot data: Nu / Pr^0.4 vs Re for the three, water at 42 C, Tw = Tb + 20
    out = []
    for i in range(41):
        re = 10 ** (3.6 + i * (5.0 - 3.6) / 40)
        pr = m["pr"]
        out.append([re, model.nu_dittus_boelter(re, pr),
                    model.nu_sieder_tate(re, pr, m["mu"], c.props(m["Tm"] + 20, "mu")),
                    model.nu_gnielinski(re, pr),
                    model.nu_colburn_analogy(re, pr, model.f_mcadams(re))])
    write_csv("diagrams/data/ch21-correlations.csv",
              ["Re", "DB", "ST", "GN", "COLB"], out)


def limits():
    m = mean_state()
    g = m["g"]
    rep = Report()
    rep.line("Limits: transition, entrance length and the mean-h correction")
    L_D = g["H"] / g["Dh"]
    rep.kv("L / D_h", L_D, ".1f")
    corr = 1.0 + (g["Dh"] / g["H"]) ** (2.0 / 3.0)
    rep.kv("Gnielinski length factor 1+(D/L)^(2/3)", corr, ".4f")
    # Entrance lengths of a SLOT (parallel plates), laminar, at Re = 2300:
    # hydrodynamic 0.011 Re D_h (Chapter 20, eq-ch20-entrance; the round
    # tube's 0.056 does not apply); thermal, both walls at uniform flux,
    # velocity already developed: L*_th = L/(D_h Re Pr) = 0.0115439
    # (Shah and Bhatti 1987, read in Crespi-Llorens and Galanis 2017).
    ent = R("ch21_corr.entrance_lengths")
    rep.kv("hydrodynamic entrance, laminar slot, Re 2300", ent["hydro_slot"] * 2300 * g["Dh"] * 100,
           ".1f", "cm")
    rep.kv("thermal entrance, laminar slot (H), Re 2300", ent["thermal_slot_H"] * 2300 * m["pr"]
           * g["Dh"] * 100, ".1f", "cm")
    rep.kv("  Prandtl number used", m["pr"], ".3f")
    rows = []
    nu_lam = model.NU_LAM_UHF_2SIDES * g["Dh"] / g["Dh_slit"]
    for frac in (1.0, 0.5, 0.3, 0.2, 0.12, 0.1, 0.05):
        v = m["v"] * frac
        re = model.reynolds(m["rho"], v, g["Dh"], m["mu"])
        regime = "turbulent" if re > 1e4 else ("transition" if re > 2300 else "laminar")
        nu_db = model.nu_dittus_boelter(re, m["pr"])
        nu_gn = f"{model.nu_gnielinski(re, m['pr']):.1f}" if re >= 3000 else "-"
        rows.append([frac, re, regime, nu_db, nu_gn, nu_lam, model.nu_rule(re, m["pr"], nu_lam)])
    rep.table(["flow", "Re", "regime", "Nu DB", "Nu Gn", "Nu lam", "Nu rule"], rows,
              [".2f", ".0f", "", ".1f", "", ".2f", ".1f"])
    rep.line("Nu on D_h; '-': below 3000, outside the Gnielinski range")
    re_x = model.bisect(lambda r_: model.nu_gnielinski(r_, m["pr"]) - model.nu_dittus_boelter(r_, m["pr"]),
                        3000.0, 2e4, tol=1e-3)
    rep.kv("Re where Gnielinski = Dittus-Boelter (Pr above)", re_x, ".0f")
    rep.kv("viscosity of water at 40 / 60 / 80 C",
           f"{c.props(40.0, 'mu') * 1e4:.2f} / {c.props(60.0, 'mu') * 1e4:.2f} / "
           f"{c.props(80.0, 'mu') * 1e4:.2f}", unit="1e-4 Pa s")
    rep.save("companion/ch21/expected/l_limits.txt")


if __name__ == "__main__":
    laminar()
    analogy()
    correlations()
    limits()
