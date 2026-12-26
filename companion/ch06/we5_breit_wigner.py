"""WE 6-5 (A): single-level Breit-Wigner shape of the U-238 6.67 eV
resonance (ENDF/B-VIII.0 parameters, used here as an illustrative single
level): capture, elastic with potential interference, total, at 0 K."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv


# [start: solve]
def params():
    r = inp.resonances("U-238")
    e0, j, gn, gg = next(x for x in r["rows"] if x[0] > 0)
    return e0, gn, gg, m.spin_factor(j, r["spin"]), r["awr"], r["radius_fm"]


def shape(e):
    e0, gn, gg, gj, awr, rad = params()
    return m.slbw_single(e, e0, gn, gg, gj, awr, rad)


def solve():
    e0, gn, gg, gj, awr, rad = params()
    gam = gn + gg
    s0 = m.peak_sigma0(e0, gn, gam, gj, awr)
    e = np.linspace(e0 - 2.0, e0 + 2.0, 400001)
    s = shape(e)
    i_min = int(np.argmin(s["elastic"][e < e0]))
    e_min = e[e < e0][i_min]
    i_pk = int(np.argmax(s["total"]))
    pts = [e0 - 10 * gam, e0 - gam, e0 - gam / 2, e0, e0 + gam / 2, e0 + gam,
           e0 + 10 * gam]
    tab = []
    for x in pts:
        sx = shape([x])
        tab.append((x, float(sx["capture"][0]), float(sx["elastic"][0]),
                    float(sx["total"][0])))
    kappa = math.sqrt(2 * m.MN_EV * e0) / m.HBARC_EVFM * awr / (awr + 1)
    lam_bar = 1.0 / kappa
    return dict(e0=e0, gn=gn, gg=gg, gam=gam, gj=gj, s0=s0, pot=s["potential"],
                e_min=e_min, el_min=s["elastic"][e < e0][i_min],
                e_pk=e[i_pk], tot_pk=s["total"][i_pk], tab=tab,
                lam_bar=lam_bar,
                area_c=m.trapz(s["capture"], e))
# [end: solve]


def main():
    x = solve()
    r = Report()
    r.kv("E_r", x["e0"], ".5f", "eV")
    r.kv("Gamma_n, Gamma_gamma", f"{1e3 * x['gn']:.4f}, {1e3 * x['gg']:.3f}", "", "meV")
    r.kv("Gamma total", 1e3 * x["gam"], ".3f", "meV")
    r.kv("1/k at E_r (CM wave number k)", x["lam_bar"], ".1f", "fm")
    r.kv("sigma_pk = (4 pi/k^2) g_J Gn/G", x["s0"], ".5g", "b")
    r.kv("peak capture sigma_pk Gg/G", x["s0"] * x["gg"] / x["gam"], ".5g", "b")
    r.kv("potential scattering 4 pi R^2", x["pot"], ".4g", "b")
    r.kv("elastic minimum (below E_r) at", x["e_min"], ".4f", "eV")
    r.kv("elastic minimum value", x["el_min"], ".4g", "b")
    r.kv("total maximum at", x["e_pk"], ".5f", "eV")
    r.kv("capture area in E_r +- 2 eV", x["area_c"], ".4g", "b eV")
    r.kv("(pi/2) sigma_pk Gg (area, Gn const)", math.pi / 2 * x["s0"] * x["gg"], ".4g",
         "b eV")
    r.line()
    r.table(["E eV", "capture b", "elastic b", "total b"],
            [list(t) for t in x["tab"]], [".4f", ".4g", ".4g", ".4g"])
    r.line("rows: E_r -10G, -G, -G/2, E_r, +G/2, +G, +10G")
    r.save("companion/ch06/expected/we5_breit_wigner.txt")
    e = np.concatenate([np.linspace(x["e0"] - 1.5, x["e0"] + 1.5, 801)])
    s = shape(e)
    d = m.doppler_capture(e, [[x["e0"], 0.5, x["gn"], x["gg"]]], 236.0058, 0.0, 293.6)
    write_csv("diagrams/data/ch06-bw.csv", ["E", "cap", "el", "tot", "cap294"],
              [[e[i], s["capture"][i], s["elastic"][i], s["total"][i], d[i]]
               for i in range(e.size)], ".5g")


if __name__ == "__main__":
    main()
