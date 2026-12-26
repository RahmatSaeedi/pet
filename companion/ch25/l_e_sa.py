"""Lessons e-sa and e-carrier: specific activity of the activation routes,
atom fraction of the product, and the stable carrier of the indirect route.
Outputs: expected/l_e_sa.txt, expected/l_e_sa2.txt (the lutetium that is left,
two maxima on two days), expected/l_e_carrier.txt, diagrams/data/ch25-sa.csv,
ch25-sa2.csv, ch25-sa-pts.csv, ch25-atoms.csv
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize_scalar

import common as c
from common import Report, m, data
from homayoun.report import write_csv


# [start: solve]
def sa_gbq_per_mg(n_product: float, lam: float, n_element_atoms: float,
                  el: str) -> float:
    """Specific activity of the ELEMENT: lam N_P / (mass of the element)."""
    mass_mg = n_element_atoms * m.element_weight(el) / c.NA * 1e3
    return lam * n_product / mass_mg / 1e9


def lu_direct_eob(theta, t_s):
    sc = c.lu_direct()
    sc["theta176"] = theta
    a = c.lu_atoms(sc)
    net = c.lu_network(sc)
    n = net.advance([a["n175"], a["n176"], 0, 0], t_s, True)
    return sc, a, n


def day_of_max_sa(theta, hi=60.0):
    """Day on which GBq per mg of the lutetium LEFT is largest, and its value."""
    f = lambda t: -c.sa_lu_left(lu_direct_eob(theta, t * c.DAY)[2])
    res = minimize_scalar(f, bounds=(3.0, hi), method="bounded",
                          options={"xatol": 1e-4})
    return res.x, -res.fun
# [end: solve]


def sa_against_time():
    """Report l_e_sa2: atoms, atom fraction and specific activity against T."""
    from l_c_coupled import lu_pair
    free = c.sa_free_gbq_per_mg("Lu-177")
    _, p, b, a_ = lu_pair()
    t_star = m.t_max(b, a_) / c.DAY
    r = Report()
    r.line("Direct route in the trap: lutetium LEFT at the end of T days")
    rows = []
    for name, th, days in (
            ("natural", data.abundance("Lu-176"), (7.0,)),
            ("60 %", 0.60, (3.0, 7.0, t_star, 14.0, 17.2, 21.0, 28.0)),
            ("99 %", 0.99, (7.0,)),
            ("100 %", 1.0, (7.0, t_star, 21.0, 40.0))):
        for d in days:
            sc, a, n = lu_direct_eob(th, d * c.DAY)
            z = c.lu_left(n)
            sa = c.sa_lu_left(n)
            rows.append([name, d, z["atoms"] / a["n_total"],
                         n[2] / a["n_total"], z["x177"], sa, sa / free,
                         n[2] * sc["lam177"] / 1e9 / sc["mass_mg"]])
    r.table(["target", "T d", "Lu left", "N177/N0", "x177", "GBq/mg",
             "/SA_free", "per mg fresh"], rows,
            ["s", ".2f", ".4f", ".4f", ".4f", ".1f", ".4f", ".1f"])
    r.line("Lu left = (Lu-175 + Lu-176 + Lu-177 + Lu-177m) / atoms at the start;")
    r.line("x177 and GBq/mg are for the lutetium that is LEFT;")
    r.line("per mg fresh = per mg of the lutetium of the unirradiated target")
    r.line()
    d60, s60 = day_of_max_sa(0.60)
    x60 = c.lu_left(lu_direct_eob(0.60, d60 * c.DAY)[2])["x177"]
    d1, s1 = day_of_max_sa(1.0, 200.0)
    x1 = c.lu_left(lu_direct_eob(1.0, d1 * c.DAY)[2])["x177"]
    r.kv("day of the largest ACTIVITY", t_star, ".2f", "d")
    r.kv("day of the largest SPECIFIC activity, 60 %", d60, ".2f", "d")
    r.kv("   its value", s60, ".1f", "GBq/mg")
    r.kv("   its atom fraction", x60, ".4f")
    r.kv("day of the largest specific activity, 100 %", d1, ".1f", "d")
    r.kv("   its atom fraction (with the isomer in the count)", x1, ".4f")
    r.kv("two-step limit x -> p/(p+a-b), pure Lu-176",
         p / (p + a_ - b), ".4f")
    r.kv("rho = b/a", b / a_, ".4f")
    r.line()
    # where the 100 starting atoms of the 60 % target are after 7 d
    sc, a, n = lu_direct_eob(0.60, 7 * c.DAY)
    dec, brn = decayed_and_burnt(sc, a, 7.0)
    r.line("100 atoms of the 60 % target, after 7 d")
    for k, v in (("Lu-175", n[0]), ("Lu-176", n[1]), ("Lu-177", n[2]),
                 ("Lu-177m", n[3])):
        r.kv(k, 100 * v / a["n_total"], ".2f")
    r.kv("Lu-177 decayed to Hf-177", 100 * dec / a["n_total"], ".2f")
    r.kv("Lu-177 burnt, now Hf-178", 100 * brn / a["n_total"], ".2f")
    r.save("companion/ch25/expected/l_e_sa2.txt")
    # curves: activity and specific activity, each divided by its maximum
    A = lambda t: lu_direct_eob(0.60, t * c.DAY)[2][2]
    amax = A(t_star)
    tt = np.linspace(0.25, 28, 112)
    write_csv("diagrams/data/ch25-sa2.csv", ["t_d", "activity", "sa"],
              [[t, A(t) / amax, c.sa_lu_left(lu_direct_eob(0.60, t * c.DAY)[2]) / s60]
               for t in tt], ".6g")
    write_csv("diagrams/data/ch25-sa-pts.csv", ["t_d", "y"],
              [[t_star, 1.0], [d60, 1.0]], ".6g")
    rows = []
    for t in np.linspace(0, 28, 57):
        sc, a, n = lu_direct_eob(0.60, t * c.DAY)
        q = [100 * v / a["n_total"] for v in n]
        rows.append([t, q[0], q[0] + q[1], q[0] + q[1] + q[2]])
    write_csv("diagrams/data/ch25-atoms.csv", ["t_d", "lu175", "to176", "to177"],
              rows, ".6g")


def decayed_and_burnt(sc, a, T_d, steps=2000):
    """Atoms of Lu-177 that decayed and that captured a neutron in T_d days."""
    net = c.lu_network(sc)
    t = np.linspace(0.0, T_d * c.DAY, steps + 1)
    n0 = [a["n175"], a["n176"], 0, 0]
    y = np.array([net.advance(n0, x, True)[2] for x in t])
    area = float(np.sum((y[1:] + y[:-1]) / 2 * np.diff(t)))
    return sc["lam177"] * area, sc["burn"] * area


def main():
    r = Report()
    free_lu = c.sa_free_gbq_per_mg("Lu-177")
    free_cu = c.sa_free_gbq_per_mg("Cu-64")
    free_i = c.sa_free_gbq_per_mg("I-131")
    free_mo = c.sa_free_gbq_per_mg("Mo-99")
    r.line("Carrier-free specific activity, GBq per mg of the nuclide")
    r.table(["nuclide", "T1/2", "GBq/mg"],
            [["Lu-177", "6.644 d", free_lu], ["Cu-64", "12.70 h", free_cu],
             ["I-131", "8.025 d", free_i], ["Mo-99", "65.92 h", free_mo]],
            ["s", "s", ".5g"])
    r.line()
    rows = []
    for name, th in (("Lu natural", data.abundance("Lu-176")),
                     ("Lu enriched", c.lu_direct()["theta176"])):
        sc, a, n = lu_direct_eob(th, 7 * c.DAY)
        z = c.lu_left(n)
        sa = c.sa_lu_left(n)
        theta_p = z["x177"]
        mbar = z["mass_mg"] * 1e-3 * c.NA / z["atoms"]
        rows.append([name, th, theta_p, sa, sa / free_lu,
                     theta_p * m.molar("Lu-177") / mbar])
    r.line("Direct route, 7 d in the trap (per mg of the lutetium left at EOB)")
    r.table(["target", "theta176", "N177/N_Lu", "SA GBq/mg", "SA/SA_free",
             "theta M/Mbar"], rows, ["s", ".5f", ".5f", ".4g", ".5f", ".5f"])
    r.line("SA/SA_free = (N_177/N_Lu) M_177 / Mbar_Lu : atom fraction times")
    r.line("the mass ratio of the nuclide to the element")
    r.line()
    # copper: (n,gamma) on natural Cu, 2 d
    cu = c.cu_scenario()
    lam = cu["lam64"]
    n63 = cu["cu_mg"] * 1e-3 * c.NA / m.element_weight("Cu") * data.abundance("Cu-63")
    ntot = cu["cu_mg"] * 1e-3 * c.NA / m.element_weight("Cu")
    n64 = float(m.two_step(n63, cu["r63"], cu["r63"], lam, cu["t_irr"]))
    sa_cu = sa_gbq_per_mg(n64, lam, ntot, "Cu")
    # tellurium -> iodine and molybdenum
    te = c.te_scenario()
    n_te = c.te_atoms(te)
    ten = c.te_network(te).advance([n_te, 0, 0, 0], te["t_irr"], True)
    mo_n = 1.0
    r98 = c.r_ng("Mo-98")
    rows = [["Cu-63(n,g) 2 d", n64 / ntot, sa_cu, sa_cu / free_cu],
            ["Mo-98(n,g) 7 d", None, None, None]]
    nmo = float(m.two_step(1.0, r98, r98, m.lam("Mo-99"), 7 * c.DAY))
    th_mo = data.abundance("Mo-98")
    sa_mo = m.lam("Mo-99") * nmo * th_mo * c.NA / m.element_weight("Mo") / 1e9 * 1e-3
    rows[1] = ["Mo-98(n,g) 7 d", nmo * th_mo, sa_mo, sa_mo / free_mo]
    r.line("Other (n,g) routes: element carrier of the same element")
    r.table(["route", "atom fraction", "SA GBq/mg", "SA/SA_free"], rows,
            ["s", ".3e", ".4g", ".3e"])
    r.line("Te-130(n,g) gives I-131 of ANOTHER element: after the iodine is")
    r.line("separated its carrier is only stable iodine from other sources")
    r.save("companion/ch25/expected/l_e_sa.txt")

    # SA fraction versus irradiation time
    tt = np.linspace(0.5, 28, 56)
    rowsc = []
    for t in tt:
        _, a1, n1 = lu_direct_eob(data.abundance("Lu-176"), t * c.DAY)
        _, a2, n2 = lu_direct_eob(c.lu_direct()["theta176"], t * c.DAY)
        _, a3, n3 = lu_direct_eob(1.0, t * c.DAY)
        rowsc.append([t] + [c.lu_left(x)["x177"] for x in (n1, n2, n3)])
    write_csv("diagrams/data/ch25-sa.csv", ["t_d", "natural", "enriched", "pure"],
              rowsc, ".6g")
    sa_against_time()

    # ---- carrier of the indirect route
    k = Report()
    sc = c.yb_scenario()
    k.line("Indirect route: stable Lu-175 formed with Lu-177 (Yb-174 cross")
    k.line("section and Yb-175 half-life recalled, not re-read)")
    a = c.yb_atoms(sc)
    n = c.yb_network(sc).advance([a["n176"], 0, 0, a["n174"], 0, 0], sc["t_irr"], True)
    z = c.yb_network(sc).advance(n, 3 * c.DAY, False)
    k.line("enriched target: EOB against 72 h later")
    k.kv("175/177 at EOB", n[5] / n[2], ".4f")
    k.kv("175/177 at 72 h", z[5] / z[2], ".4f")
    k.kv("Lu-177, 72 h / EOB", z[2] / n[2], ".3f")
    k.kv("Lu-175, 72 h / EOB", z[5] / n[5], ".3f")
    k.kv("SA/SA_free at EOB (real masses)", c.sa_ratio_yb(n), ".4f")
    k.kv("SA/SA_free at 72 h (real masses)", c.sa_ratio_yb(z), ".4f")
    k.line()
    rows = []
    for name, th176, th174 in (
            ("natural Yb", data.abundance("Yb-176"), data.abundance("Yb-174")),
            ("enriched Yb-176", sc["th176"], sc["th174"])):
        s2 = dict(sc, th176=th176, th174=th174)
        a = c.yb_atoms(s2)
        net = c.yb_network(s2)
        n = net.advance([a["n176"], 0, 0, a["n174"], 0, 0], s2["t_irr"], True)
        n = net.advance(n, 3 * c.DAY, False)       # 3 d cooling
        rows.append([name, th176, th174, n[2], n[5], n[5] / n[2],
                     n[2] / (n[2] + n[5])])
    k.table(["Yb target", "th176", "th174", "N Lu177", "N Lu175",
             "175/177", "177 frac"], rows,
            ["s", ".4f", ".4f", ".3e", ".3e", ".4g", ".4g"])
    k.line("Lu-177 frac = Lu-177 atoms among the lutetium atoms, 3 d after EOB,")
    k.line("1 g of Yb element, 7 d in the trap, burn-out on")
    k.save("companion/ch25/expected/l_e_carrier.txt")


if __name__ == "__main__":
    main()
