"""Chapter 19, groups c and d: the single slab, the composite plate, asymmetric
cooling, extra layers (contact, oxide), k(T) and a non-uniform source.

Outputs: expected/l_slab.txt, l_composite.txt, l_asym.txt, l_layers.txt,
l_kvar.txt, l_nonuni.txt; plot data diagrams/data/ch19-profile.csv,
ch19-asym.csv.
"""
from __future__ import annotations

import numpy as np

from c19 import R, Report, write_csv, model, plate, ch13, ch15, k_oxide, oxide_cases


def base():
    """The two heat-flux cases of the chapter: the mean plate surface flux
    (plate share of the power) and the benchmark-specification hot spot
    (mean x the product 2.520 of the three specification factors, Ch 15)."""
    p = plate()
    q3 = model.q3_mean(p.P, 1 - p.fd, p.V_meat)
    prod = ch15()["product"]
    c13 = ch13()
    Tb = R("hrr.inlet_temperature") + c13["dT"] / 2
    return p, q3, prod, c13["h"], Tb


def props():
    p = plate()
    from c19 import water_props, k_oxide as kox_
    w = water_props(40.0)
    kox, _ = kox_()
    r = Report()
    rows = [["meat LEU (UAlx-Al)", p.km, p.rho_m, p.cp_m, p.km / (p.rho_m * p.cp_m)],
            ["meat HEU", R("plate19.meat_conductivity_heu") * 100, "-", "-", "-"],
            ["clad Al", p.kc, p.rho_c, p.cp_c, p.kc / (p.rho_c * p.cp_c)],
            ["oxide (boehmite)", kox, "-", "-", "-"],
            ["water 40 C, 1.7 bar", w["k"], w["rho"], w["cp"] * 1e3, w["k"] / (w["rho"] * w["cp"] * 1e3)]]
    r.table(["material", "k W/mK", "rho kg/m3", "cp J/kgK", "alpha m2/s"], rows,
            ["", ".3f", ".1f", ".1f", ".3e"])
    r.kv("clad / water conductivity", p.kc / w["k"], ".0f")
    r.kv("clad / oxide conductivity", p.kc / kox, ".1f")
    r.kv("meat conduction time a^2/alpha", p.a ** 2 / (p.km / (p.rho_m * p.cp_m)) * 1e3, ".3f", "ms")
    r.kv("clad conduction time t_c^2/alpha", p.c ** 2 / (p.kc / (p.rho_c * p.cp_c)) * 1e3, ".3f", "ms")
    r.save("companion/ch19/expected/l_props.txt")


def slab():
    p, q3, prod, h, Tb = base()
    r = Report()
    r.kv("meat q''' (plate share), mean", q3 * 1e-6, ".1f", "W/cm3")
    r.kv("meat half-thickness a", p.a * 1e3, ".3f", "mm")
    r.kv("meat conductivity", p.km, ".1f", "W/(m K)")
    r.kv("film coefficient h (Ch 21)", h, ".0f", "W/(m2 K)")
    r.kv("water temperature T_b (midplane)", Tb, ".2f", "C")
    r.kv("Biot number h a / k_m", h * p.a / p.km, ".4f")
    x = np.array([0.0, p.a / 2, p.a])
    T = model.slab_profile(x, q3, p.a, p.km, h, Tb)
    r.line("bare meat slab (no clad), mean source")
    r.table(["x / a", "T C"], [[xi / p.a, Ti] for xi, Ti in zip(x, T)], [".2f", ".3f"])
    r.kv("centre - surface", T[0] - T[-1], ".3f", "K")
    r.kv("surface - water", T[-1] - Tb, ".3f", "K")
    r.kv("mean of the parabola above surface", (2 / 3) * (T[0] - T[-1]), ".3f", "K")
    r.save("companion/ch19/expected/l_slab.txt")


def composite():
    p, q3, prod, h, Tb = base()
    r = Report()
    rows = []
    out = {}
    for name, f in (("mean plate", 1.0), ("spec hot spot", prod)):
        res = model.composite(q3 * f, p.a, p.c, p.km, p.kc, h, Tb)
        out[name] = res
        T = res["T"]
        rows.append([name, res["qs"] * 1e-4, T["centre"], T["meat_surface"],
                     T["film_in"], Tb])
    r.kv("resistance meat a/(2 k_m)", p.a / (2 * p.km) * 1e6, ".3f", "1e-6 m2K/W")
    r.kv("resistance clad c/k_c", p.c / p.kc * 1e6, ".3f", "1e-6 m2K/W")
    r.kv("resistance film 1/h", 1 / h * 1e6, ".3f", "1e-6 m2K/W")
    Rt = out["mean plate"]["R_tot"]
    r.kv("total", Rt * 1e6, ".3f", "1e-6 m2K/W")
    r.kv("film share of the total", (1 / h) / Rt, ".4f")
    r.kv("specification product (Ch 15)", prod, ".3f")
    r.table(["case", "q'' W/cm2", "T centre", "T meat/clad", "T wall", "T_b"],
            rows, ["", ".2f", ".2f", ".2f", ".2f", ".2f"])
    for name in ("mean plate", "spec hot spot"):
        res = out[name]
        qs = res["qs"]
        r.line(f"{name}: drops meat {qs * res['R']['meat']:.3f}, clad "
               f"{qs * res['R']['clad']:.3f}, film {qs * res['R']['film']:.2f} K")
    r.kv("centre minus mean meat T, mean plate", out["mean plate"]["T"]["centre"]
         - out["mean plate"]["T"]["mean_meat"], ".3f", "K")
    r.save("companion/ch19/expected/l_composite.txt")
    x = np.linspace(0, p.a + p.c, 64)
    write_csv("diagrams/data/ch19-profile.csv", ["x_mm", "T_mean", "T_hot"],
              [[xi * 1e3, a1, a2] for xi, a1, a2 in zip(
                  x, model.composite_profile(x, q3, p.a, p.c, p.km, p.kc, h, Tb),
                  model.composite_profile(x, q3 * prod, p.a, p.c, p.km, p.kc, h, Tb))])


def asym():
    p, q3, prod, h, Tb = base()
    case = R("ch19.asym_case")
    r = Report()
    r.line("asymmetric cooling, mean source: right face h_R = ratio x h")
    rows = []
    for ratio in case["h_ratio"]:
        for dTb in case["dTb_K"]:
            RL = p.c / p.kc + 1 / h
            RR = p.c / p.kc + 1 / (ratio * h)
            res = model.asym(q3, p.a, p.km, RL, RR, Tb, Tb + dTb)
            rows.append([ratio, dTb, res["x0"] / p.a, res["share_R"], res["Tmax"],
                         res["TsR"], res["TsL"]])
    r.table(["h_R/h", "dT_b K", "x0/a", "share R", "T max", "T_s R", "T_s L"],
            rows, [".1f", ".1f", "+.3f", ".4f", ".2f", ".2f", ".2f"])
    sym = model.composite(q3, p.a, p.c, p.km, p.kc, h, Tb)
    r.kv("symmetric T max (check)", sym["T"]["centre"], ".2f", "C")
    r.save("companion/ch19/expected/l_asym.txt")
    # profile data for the figure: h_R = 0.6 h, dT_b = 0
    RL = p.c / p.kc + 1 / h
    RR = p.c / p.kc + 1 / (0.6 * h)
    res = model.asym(q3, p.a, p.km, RL, RR, Tb, Tb)
    xs = np.linspace(-p.a, p.a, 41)
    T = res["Tmax"] - q3 * (xs - res["x0"]) ** 2 / (2 * p.km)
    write_csv("diagrams/data/ch19-asym.csv", ["x_mm", "T"],
              [[xi * 1e3, ti] for xi, ti in zip(xs, T)])


def layers():
    p, q3, prod, h, Tb = base()
    kox, sox = k_oxide()
    r = Report()
    r.kv("oxide conductivity (Griess 1961)", kox, ".3f", "W/(m K)")
    r.kv("  its 1-sigma", sox, ".3f", "W/(m K)")
    r.kv("clad / oxide conductivity", p.kc / kox, ".1f")
    rows = []
    r.line("spec hot spot, oxide band of Ch 24 (Pawel lower, Griess upper)")
    for lab, t_um in oxide_cases():
        lay = [(t_um * 1e-6, kox)] if t_um > 0 else []
        res = model.composite(q3 * prod, p.a, p.c, p.km, p.kc, h, Tb, layers=lay)
        d_ox = res["qs"] * t_um * 1e-6 / kox
        rtot = res["qs"] / (res["T"]["centre"] - Tb)
        rows.append([lab, t_um, d_ox, res["T"]["centre"], (1 / h) * rtot])
    r.table(["band end", "oxide um", "dT oxide K", "T centre C", "film share"], rows,
            ["", ".3f", ".2f", ".2f", ".3f"])
    r.line("imperfect meat/clad bond (contact conductance h_c), mean plate")
    rows = []
    for hc in R("ch19.contact_h"):
        res = model.composite(q3, p.a, p.c, p.km, p.kc, h, Tb, h_contact=hc)
        rows.append([hc, res["qs"] / hc, res["T"]["centre"]])
    r.table(["h_c W/m2K", "dT contact K", "T centre C"], rows, [".1e", ".3f", ".2f"])
    r.kv("clad-equivalent thickness of 10 um oxide", 10e-6 * p.kc / kox * 1e3, ".3f", "mm")
    r.save("companion/ch19/expected/l_layers.txt")


def kvar():
    p, q3, prod, h, Tb = base()
    kt = R("ch19.k_temperature")
    r = Report()
    r.kv("beta of the meat (teaching)", kt["beta_meat_per_K"], ".1e", "1/K")
    r.kv("reference temperature", kt["T_ref_C"], ".1f", "C")
    rows = []
    for name, f in (("mean plate", 1.0), ("spec hot spot", prod), ("3 x hot spot (thought)", 3 * prod)):
        res = model.composite(q3 * f, p.a, p.c, p.km, p.kc, h, Tb)
        Ts = res["T"]["meat_surface"]
        Tc0 = res["T"]["centre"]
        Tc = model.kvar_centre(q3 * f, p.a, p.km, kt["beta_meat_per_K"], kt["T_ref_C"], Ts)
        d0 = Tc0 - Ts
        first = -kt["beta_meat_per_K"] * ((Ts - kt["T_ref_C"]) + 0.5 * d0)
        rows.append([name, Ts, d0, Tc - Ts, (Tc - Tc0) / d0, first])
    r.table(["case", "T_s C", "drop k0 K", "drop k(T) K", "rel. change", "1st order"], rows,
            ["", ".2f", ".4f", ".4f", "+.5f", "+.5f"])
    r.line("1st order = -beta [(T_s - T_r) + d/2]: k at the midpoint of the meat")
    r.save("companion/ch19/expected/l_kvar.txt")


def nonuni():
    p, q3, prod, h, Tb = base()
    r = Report()
    rows = []
    for eps in R("ch19.flux_depression"):
        ratio = model.nonuniform_drop_ratio(eps)
        drop = q3 * p.a * p.a / (2 * p.km) * ratio
        rows.append([eps, ratio, drop])
    r.table(["eps", "drop/uniform", "drop K (mean)"], rows, [".3f", ".5f", ".4f"])
    r.save("companion/ch19/expected/l_nonuni.txt")


def cladsrc():
    """Part of the plate heat deposited in the clad (betas, gammas): the
    plate total per unit area is kept; a share s_c moves from meat to clad."""
    p, q3, prod, h, Tb = base()
    r = Report()
    rows = []
    for f, name in ((1.0, "mean"), (prod, "spec hot")):
        Q = q3 * f * p.a                              # W/m2 per face
        for sc in R("ch19.clad_source_share"):
            qm = (1 - sc) * Q
            d_meat = qm * p.a / (2 * p.km)
            d_clad = qm * p.c / p.kc + sc * Q * p.c / (2 * p.kc)
            d_film = Q / h
            rows.append([name, sc, d_meat, d_clad, d_film, Tb + d_meat + d_clad + d_film])
    r.table(["case", "s_c", "meat K", "clad K", "film K", "T_0 C"], rows,
            ["", ".2f", ".4f", ".4f", ".3f", ".3f"])
    Q = q3 * prod * p.a
    r.kv("change of T_0 per 1 % moved (hot)", -0.01 * Q * (p.a / (2 * p.km) + p.c / (2 * p.kc)) * 1e3,
         ".2f", "mK")
    r.save("companion/ch19/expected/l_cladsrc.txt")


if __name__ == "__main__":
    cladsrc()
    props()
    slab()
    composite()
    asym()
    layers()
    kvar()
    nonuni()
