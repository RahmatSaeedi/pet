"""Data for the Chapter 30 figures that have no program of their own
(v5 rewrite): container and volume response, collection efficiency, impurity
growth on a common time axis, and the two uncertainty budgets as bars.

    python companion/ch30/figs.py
"""
import math

import numpy as np

import calib as k
import common as c
import l_h_hpge as hp
import lib_c as lc
import model as m

Z_BOTTOM = 8.0


def geometry() -> None:
    """K(container, volume) / K(point at the well centre), Lu-177 and F-18."""
    cc = c.t30("container")
    rows = []
    for v in (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
        row = [v]
        for nuc in ("Lu-177", "F-18"):
            kc = lc.k_resp(nuc)
            for r in (cc["vial_radius_cm"], cc["syringe_radius_cm"]):
                row.append(lc.k_column(nuc, Z_BOTTOM, v, r) / kc)
        rows.append(row)
    c.csv("geometry", ["V", "lu_vial", "lu_syr", "f_vial", "f_syr"], rows)


def collect() -> None:
    a_s = c.t30("saturation")["a_s_GBq"]
    rows = [[a, m.collection_efficiency(a, a_s)] for a in np.geomspace(0.1, 1000, 41)]
    c.csv("collect", ["A", "eta"], rows)


def growth() -> None:
    """rho(t)/rho(0) against t in half-lives of the product."""
    cases = {"mo": ("Tc-99m", "Mo-99"), "ge": ("Ga-68", "Ge-68"), "lu": ("Lu-177", "Lu-177m")}
    x = np.linspace(0.0, 4.0, 41)
    cols = {}
    for key, (p, i) in cases.items():
        lp, li = c.lam_s(p), c.lam_s(i)
        t = x * math.log(2) / lp
        cols[key] = m.ratio_after(1.0, lp, li, t)
    rows = [[xx, 2 ** xx, cols["mo"][j], cols["ge"][j], cols["lu"][j]] for j, xx in enumerate(x)]
    c.csv("growth", ["x", "pure", "mo", "ge", "lu"], rows)


def budgets() -> None:
    """|p_i| u_i in % for the dose-calibrator (F-18) and germanium (Lu-177) budgets."""
    dc = k.dc_budget("F-18")
    fit = k.fit_efficiency(k.calibration_record())
    cr = hp.count_record(fit)
    ig = c.gamma_I("Lu-177", hp.E2)
    hg = k.hpge_budget(fit, hp.E2, cr["net"], cr["u"], (hp.E2, ig, 0.04 / 10.41),
                       c.lam_s("Lu-177"), 0.0, cr["t"])
    c.csv("budget-dc", ["i", "key", "cu"], [[j, x["key"], x["cu"] * 100] for j, x in enumerate(dc)])
    c.csv("budget-hp", ["i", "key", "cu"], [[j, x["key"], x["cu"] * 100] for j, x in enumerate(hg)])


if __name__ == "__main__":
    geometry()
    collect()
    growth()
    budgets()
