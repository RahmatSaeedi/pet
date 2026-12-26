"""WE 9-4 (N): k_inf of the HRR LEU plate cell versus the water-to-meat
volume ratio (half water channel scanned, A-167): eta, f, p, epsilon and
k_inf; the same with epithermal absorption in U-235 (A-176); Monte Carlo points
beside them; the maximum; and the effect of a 10 % lower water density on the
cell and on the bare-equivalent core, set beside the ANL whole-core result
(TECDOC-643 G-1 Table 5). Every cell has its own thermal spectrum. p from
equivalence theory with the fitted Bell factor; checked against the exact slab
integral at three points."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize_scalar

import montecarlo as mc
from common import bell_fit, cell_widths, extra_vf, four_factor, meat_anl, model, reg
from common import h_ratio, leakage, with_u235
from homayoun.report import Report, write_csv


def widths_for(w_water):
    w = cell_widths()
    w[2] = w_water
    return w


def ratio(w):
    vw, _ = extra_vf()
    return (w[2] + vw * w[3]) / w[0]


def mc_water(fuel: str = "leu") -> list[tuple[float, float, float]]:
    """Monte Carlo k_inf against the water-to-meat ratio: (ratio, k, se)."""
    runs = mc.runs("results-water-thickness.txt") + mc.runs(mc.LOADING_FILE)
    if fuel == "leu":
        runs = runs + [mc.cell_leu()]
    else:
        runs = runs + [mc.find("results-core-box-fuels.txt", geo="cell", fuel=fuel, skip="10")]
    out = []
    for r in runs:
        o = r["opt"]
        if o["geo"] != "cell" or o.get("fuel", "leu") != fuel or {"h", "scale", "m"} & set(o):
            continue
        out.append((ratio(widths_for(float(o.get("wc", cell_widths()[2])))), r["k"], r["se"]))
    return sorted(out)


def mc_maximum(points) -> tuple[float, float]:
    """Parabola in ln(ratio) through the points within 1 % of the highest."""
    top = max(k for _, k, _ in points)
    near = [(math.log(x), k) for x, k, _ in points if k > 0.99 * top]
    a, b, c = np.polyfit([x for x, _ in near], [k for _, k in near], 2)
    return math.exp(-b / (2 * a)), c - b * b / (4 * a)


def mc_density(fuel: str) -> tuple[float, float]:
    """d ln k_inf / d ln h from the runs at h = 1 and h = 0.9, and its error."""
    low = [r for f in ("results-core-box-fuels.txt", "results-water-thickness.txt")
           for r in mc.runs(f) if r["opt"]["geo"] == "cell" and r["opt"].get("h") in ("0.9", ".9")
           and r["opt"].get("fuel", "leu") == fuel][0]
    ref = mc.cell_leu() if fuel == "leu" else mc.find("results-core-box-fuels.txt", geo="cell",
                                                      fuel=fuel, skip="10")
    s = math.log(low["k"] / ref["k"]) / math.log(0.9)
    return s, math.hypot(low["se"] / low["k"], ref["se"] / ref["k"]) / abs(math.log(0.9))


def linear_terms(k0, k_low, h=0.900 / 0.993):
    """Linear (first-order) estimate of Delta ln k_eff for the water-density
    change, eq-ch09-density-coef: cell term (secant of the two cell k_inf)
    plus the fast and thermal leakage terms at the reference density."""
    lk = leakage(1.0)
    l1b2, l2b2 = lk["tau"] * lk["B2"], lk["L2"] * lk["B2"]
    cell = math.log(k_low / k0) / math.log(h)
    fast, th = 2 * l1b2 / (1 + l1b2), l2b2 / (1 + l2b2)
    coef = cell + fast + th
    return {"cell": cell, "fast": fast, "thermal": th, "coef": coef,
            "dlnk": coef * math.log(h)}


# [start: solve]
def solve():
    meat = meat_anl("leu")
    a = bell_fit()
    lo, hi, n = reg("ch09.water_gap_scan_cm")
    rows = []
    for ww in np.linspace(lo, hi, int(n)):
        w = widths_for(ww)
        d = four_factor("leu", meat, widths=w, bell=a)
        lk = leakage(h_ratio(w))
        rows.append((ww, ratio(w), d["eta"], d["f"], d["p"], d["eps"], d["k"],
                     d["k"] * lk["P_FNL"] * lk["P_TNL"], with_u235(d, meat, 1.0, w)))

    def top(value, fuel="leu"):
        """Water width of the largest value(d, meat, w)."""
        m = meat_anl(fuel)

        def neg(x):
            w = widths_for(x)
            return -value(four_factor(fuel, m, widths=w, bell=a), m, w)
        b = minimize_scalar(neg, bounds=(0.005, hi), method="bounded", options={"xatol": 1e-4})
        return ratio(widths_for(b.x)), -b.fun
    plain = lambda d, m, w: d["k"]
    epi = {fu: (lambda d, m, w, fu=fu: with_u235(d, m, 1.0, w, fu)) for fu in ("leu", "heu")}
    tops = {"leu": top(plain), "leu5": top(epi["leu"]), "heu": top(plain, "heu"),
            "heu5": top(epi["heu"], "heu")}
    w0 = cell_widths()
    nom = four_factor("leu", meat, bell=a)
    checks = []
    for ww in (0.06, w0[2], 0.3):
        w = widths_for(ww)
        checks.append((ww, four_factor("leu", meat, widths=w, bell=a)["p"],
                       four_factor("leu", meat, widths=w)["p"]))
    sc = 0.900 / 0.993
    k_low = four_factor("leu", meat, water_scale=sc, bell=a)["k"]
    l0, l1 = leakage(1.0), leakage(sc)
    pnl = (l0["P_FNL"] * l0["P_TNL"], l1["P_FNL"] * l1["P_TNL"])
    def neg_keff(x):
        w = widths_for(x)
        lk = leakage(h_ratio(w))
        k = four_factor("leu", meat, widths=w, bell=a)["k"]
        return -k * lk["P_FNL"] * lk["P_TNL"]
    best_e = minimize_scalar(neg_keff, bounds=(lo, hi), method="bounded",
                             options={"xatol": 1e-4})
    core = reg("hrr_lattice.water_density_leu")
    heu = meat_anl("heu")
    dh = {}
    for fu, m in (("leu", meat), ("heu", heu)):
        hi_, lo_ = (four_factor(fu, m, water_scale=x, bell=a) for x in (1.0, sc))
        dh[fu] = (math.log(lo_["k"] / hi_["k"]) / math.log(sc),
                  math.log(with_u235(lo_, m, sc, None, fu) / with_u235(hi_, m, 1.0, None, fu))
                  / math.log(sc), *mc_density(fu))
    return {"a": a, "rows": rows, "tops": tops, "dh": dh, "best_k": tops["leu"][1],
            "best_ratio": tops["leu"][0], "nom": nom, "nom5": with_u235(nom, meat),
            "nom_ratio": ratio(w0), "checks": checks, "k_low": k_low,
            "core": (core[0][1], core[2][1]), "pnl": pnl,
            "keff_best_ratio": ratio(widths_for(best_e.x)),
            "keff_best": -best_e.fun}
# [end: solve]


def main():
    v = solve()
    r = Report()
    r.kv("Bell factor (fitted to exact, nominal)", v["a"], ".3f")
    r.table(["w cm", "Vw/Vmeat", "eta", "f", "p", "eps", "k_inf", "k_eff", "k_inf+U5"],
            [list(x) for x in v["rows"][::4]],
            [".3f", ".2f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("benchmark cell: Vw/Vmeat", v["nom_ratio"], ".3f")
    r.kv("benchmark cell: k_inf", v["nom"]["k"], ".4f")
    r.kv("same, with epithermal U-235", v["nom5"], ".4f")
    r.line()
    pts = {fu: mc_water(fu) for fu in ("leu", "heu")}
    r.line("Largest k_inf: water-to-meat ratio and value")
    mcm = {fu: mc_maximum(pts[fu]) for fu in pts}
    r.table(["fuel", "four factors", "", "+ epi. U-235", "", "Monte Carlo", ""],
            [["LEU 20%", *v["tops"]["leu"], *v["tops"]["leu5"], *mcm["leu"]],
             ["HEU 93%", *v["tops"]["heu"], *v["tops"]["heu5"], *mcm["heu"]]],
            ["s", ".1f", ".4f", ".1f", ".4f", ".1f", ".4f"])
    r.line()
    for fu, lab in (("leu", "LEU 20%"), ("heu", "HEU 93%")):
        r.line(f"Monte Carlo k_inf against the water-to-meat ratio, {lab}")
        rows = []
        for x, k, se in pts[fu]:
            w = widths_for(x * cell_widths()[0] - extra_vf()[0] * cell_widths()[3])
            d = four_factor(fu, meat_anl(fu), widths=w, bell=v["a"])
            rows.append([x, k, se, d["f"], d["p"], d["k"]])
        r.table(["Vw/Vmeat", "MC k_inf", "1 std. error", "f", "p", "four factors"], rows,
                [".2f", ".4f", ".4f", ".4f", ".4f", ".4f"])
        r.line()
    r.line("Water density: d ln k_inf / d ln h of the cell")
    r.table(["fuel", "four factors", "+ epi. U-235", "Monte Carlo", "1 std. error"],
            [["LEU 20%", *v["dh"]["leu"]], ["HEU 93%", *v["dh"]["heu"]]],
            ["s", "+.3f", "+.3f", "+.3f", ".3f"])
    box = [mc.find("results-core-box-fuels.txt", geo=g, **h)
           for g in ("core", "box") for h in ({}, {"h": "0.9"})]
    for lab, hi_, lo_ in (("core with trap and reflectors", box[0], box[1]),
                          ("bare box of 25 positions", box[2], box[3])):
        r.kv(f"Monte Carlo, {lab}", math.log(lo_["k"] / hi_["k"]) / math.log(0.9), "+.3f")
    r.line()
    r.table(["w cm", "p equivalence", "p exact"], [list(c) for c in v["checks"]],
            [".4f", ".5f", ".5f"])
    r.line()
    k0 = v["nom"]["k"]
    c0, c1 = v["core"]
    kc0, kc1 = k0 * v["pnl"][0], v["k_low"] * v["pnl"][1]
    r.kv("cell k_inf, water 0.993 -> 0.900", v["k_low"], ".4f")
    r.kv("bare-core estimate: P_NL nominal", v["pnl"][0], ".4f")
    r.kv("bare-core estimate: P_NL at 0.900", v["pnl"][1], ".4f")
    r.kv("bare-core estimate: k_eff nominal", kc0, ".5f")
    r.kv("bare-core estimate: k_eff at 0.900", kc1, ".5f")
    r.kv("k_eff estimate peaks at Vw/Vmeat", v["keff_best_ratio"], ".2f")
    r.kv("k_eff estimate at its peak", v["keff_best"], ".4f")
    r.line()
    lin = linear_terms(k0, v["k_low"])
    r.kv("linear: coefficient d ln k_eff/d ln h", lin["coef"], "+.4f")
    r.kv("linear: estimate of Delta ln k_eff", lin["dlnk"], "+.5f")
    r.line()
    r.line("Water density 0.993 -> 0.900 g/cm3: two measures of the change")
    rows = []
    for name, ka, kb in (("cell k_inf", k0, v["k_low"]),
                         ("bare core k_eff", kc0, kc1),
                         ("ANL core k_eff", c0, c1)):
        drho = (model.rho_from_k(kb) - model.rho_from_k(ka)) * 1e3
        rows.append([name, drho, math.log(kb / ka)])
    r.table(["case", "Delta rho mk", "Delta ln k"], rows,
            ["s", "+.2f", "+.5f"])
    r.kv("bare / ANL ratio of Delta rho", rows[1][1] / rows[2][1], ".2f")
    r.kv("bare / ANL ratio of Delta ln k", rows[1][2] / rows[2][2], ".2f")
    r.save("companion/ch09/expected/we4_moderation.txt")
    write_csv("diagrams/data/ch09-moderation.csv",
              ["w", "ratio", "eta", "f", "p", "eps", "k", "keff", "k5"],
              [list(x) for x in v["rows"]])
    write_csv("diagrams/data/ch09-mc-water.csv", ["ratio", "k", "se"], [list(x) for x in pts["leu"]])
    write_csv("diagrams/data/ch09-moderation-marks.csv",
              ["nom", "nomk", "best", "bestk", "ebest", "ebestk"],
              [[v["nom_ratio"], v["nom"]["k"], v["best_ratio"], v["best_k"],
                v["keff_best_ratio"], v["keff_best"]]])


if __name__ == "__main__":
    main()
