"""Plot data for the Chapter 29 figures (diagrams/data/ch29-*.csv)."""
from __future__ import annotations

import math

import numpy as np

import c29 as c
import l29b as B
import l29c as C
import l29d as D
import l29f as F
import l29g as G
import setup29 as s
import thermal as T
from c29 import write_csv
from setup29 import m


def out(name: str, header: list, rows) -> None:
    write_csv(f"diagrams/data/ch29-{name}.csv", header, [list(r) for r in rows])


def main() -> None:
    et = s.e_target()
    out("marginal", ["E", "g"], ((e, B.marginal(e)[2] * 1e5)
                                 for e in np.arange(3, 18.01, .1)))
    # depth in the water: energy left, share of atoms made, W/cm3 on the axis
    j0 = s.FB * s.I_F18 / s.AREA
    y0 = C.f18_yield(et)
    es = [e for e in np.arange(et, 1.0, -0.1)]
    out("depth", ["mm", "E", "share", "w"],
        ((m.rho_t(et, e, "water") * 10, e,
          C.f18_yield(et, max(e, 3.0)) / y0 if e < et else 0.0,
          j0 * m.S_at(e, "water") / 1e3) for e in es))
    g = C.gas()
    rt = g["rho_t cold g/cm2"]
    rows = []
    for t in np.arange(293.15, 621, 6):
        e = m.energy_after(et, rt * 293.15 / t, "N2")
        rows.append((t, max(e, 0), C.c11_yield(et, e) / g["Y full"]))
    out("gas", ["T", "E", "y"], rows)
    for el, a, b in (("Ni", 4, 16), ("Zn", 4, 16), ("Y", 4, 16)):
        d = c.CH[el]
        rows = []
        for e in np.arange(a, b + .01, .1):
            p, q = m.sigma_at(e, *d["main"][:2]), m.sigma_at(e, *d["p2n"][:2])
            rows.append((e, p, q))
        out("xs-" + el, ["E", "pn", "p2n"], rows)
        th = m.threshold(*d["p2n"][:2])
        out("ratio-" + el, ["E", "r"],
            ((e, D.ratio(el, e)) for e in np.arange(th + .03, 16.01, .05)
             if D.ratio(el, e) > 1e-3))
    # ratios after the end of bombardment
    x = D.case("Zn", wait=0.0)
    y = D.case("Y", wait=0.0)
    n = D.case("Ni", wait=0.0)
    gr = lambda r0, i, p, t: m.ratio_after(r0, s.T_H[i], s.T_H[p], t)
    out("purity", ["t", "r66", "r67", "zr"],
        ((t, gr(x["R0"]["Ga-66"], "Ga-66", "Ga-68", t),
          gr(x["R0"]["Ga-67"], "Ga-67", "Ga-68", t),
          gr(y["R0"]["Zr-88"], "Zr-88", "Zr-89", t))
         for t in np.arange(0, 6.01, .1)))
    out("cu64", ["t", "cu60", "cu61", "co61", "co55"],
        ((t, *(max(gr(n["R0"][k], k, "Cu-64", t), 1e-9)
               for k in ("Cu-60", "Cu-61", "Co-61", "Co-55")))
         for t in np.arange(0, 24.01, .25)))
    rows = []
    for ei in np.arange(9.5, 15.01, .25):
        eo = m.e_out_rule("Zn-68(p,n)Ga-68", "Zn", c.ZN["main"][1], ei, .8)
        z = D.case("Zn", (ei, eo))
        rows.append((ei, z["R"]["Ga-66"] * 1e3, z["R"]["Ga-67"] * 1e3,
                     z["EOB"]))
    out("ga68", ["E", "r66", "r67", "A"], rows)
    y3 = D.case("Y", (14.0, 9.0), wait=0.0)
    out("zr89", ["d", "rule", "ch3"],
        ((d, gr(y["R0"]["Zr-88"], "Zr-88", "Zr-89", 24 * d) * 1e3,
          gr(y3["R0"]["Zr-88"], "Zr-88", "Zr-89", 24 * d) * 1e3)
         for d in np.arange(0, 14.1, .25)))
    # share of the yield kept against share of the full mass
    for el in ("Ni", "Zn", "Y"):
        k, ei = c.CH[el]["main"], s.windows()[el][0]
        th = m.threshold(*k[:2])
        yf = m.yield_integral(k[0], el, th, ei, k[1])
        rows = []
        for eo in np.linspace(ei, th, 60):
            rows.append((m.rho_t(ei, eo, el) / m.rho_t(ei, th, el),
                         m.yield_integral(k[0], el, eo, ei, k[1]) / yf
                         if eo < ei else 0.0))
        out("share-" + el, ["mass", "y"], rows)
    out("layer", ["x", "made", "through"],
        ((x_, .5 * (1 - x_ ** 2), 1 - x_) for x_ in np.linspace(0, 1, 41)))
    out("cooling", ["v", "h"], ((v, T.water_h(
        v, s.GEO["channel_gap_mm"] / 1e3, F.WCH, F.T_PROP)["h"] / 1e3)
        for v in np.arange(.5, 10.01, .25)))
    z = F.zn_case()
    d = s.SPOT_MM / 1e3
    a1 = T.plate_2d(z["q_tot_peak"], d, F.WCH, z["t_back"], s.K["Cu"], z["h"])
    a2 = T.plate_2d(z["q_tot_peak"], d, F.WCH, z["t_back"], s.K["Cu"], z["h"],
                    sigma=d / 4)
    xs = a1["x"] * 1e3
    out("spread", ["x", "strip", "gauss"],
        [(-x_, u, v) for x_, u, v in zip(xs[::-1], a1["top"][::-1],
                                         a2["top"][::-1])]
        + list(zip(xs, a1["top"], a2["top"])))
    tr = F.transient()
    st = F.steps(z)
    fin = st["backing"] + st["water"]
    out("warm", ["t", "cooled", "un"],
        ((t, fin * (1 - math.exp(-t / tr["tau s"])), tr["heating K/s"] * t)
         for t in np.linspace(0, 3, 61)))
    n1, zc = G.cost("Ni"), G.cost("Zn")
    out("recovery", ["r", "ni", "zn"],
        ((r, n1["no_recovery"] * (1 - r) + n1["proc"],
          zc["no_recovery"] * (1 - r) + zc["proc"])
         for r in np.linspace(0, 1, 21)))
    ac = G.activation()
    iav = ac["mean current uA"]
    rows = []
    for t in np.linspace(0, 730, 74):
        row = [t / 365.0]
        for p, sat in (("Co-58", ac["Y Co-58"] * iav * m.protons_per_uC() / 1e6),
                       ("Co-57", ac["Y Co-57"] * iav * m.protons_per_uC() / 1e6),
                       ("Mn-52", ac["Y Mn-52"] * iav * m.protons_per_uC() / 1e6),
                       ("Zn-65", ac["Zn-65 MBq/uA sat"] * iav *
                        s.Rg("target29.annual_operation")
                        ["collimator_fraction"])):
            th = s.data.half_life(p, "d")
            on = min(t, 365.0)
            row.append(max(sat * m.M3.saturation_factor(on, th)
                           * m.M3.decay_factor(max(t - 365.0, 0), th), 1e-3))
        rows.append(row)
    out("activation", ["y", "co58", "co57", "mn52", "zn65"], rows)
    print("figure data written")


if __name__ == "__main__":
    main()
