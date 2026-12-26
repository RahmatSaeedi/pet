"""WE 11-6 (A/N): control-rod worth by perturbation theory, and where it
fails.

The homogenised rod absorber (A-203) is tuned so that the four rods of the
HRR model are worth the ANL value (TECDOC-643, Ag-In-Cd, LEU BOL). Then:
first order against exact for all four rods and for each rod alone, the
interaction (shadowing) between rods, pair by pair, and the same four rods
with a tenth of the absorber.
"""
from __future__ import annotations

from scipy.optimize import brentq

from common import R, model, hrr_solution, hrr_mesh, find, cfe, lattice_centre
from homayoun.report import Report

RATIO = 0.1                      # fast/thermal absorption of the rod (A-203)


def four_rods(dsa2: float):
    return hrr_mesh(None, True, (RATIO * dsa2, dsa2))


def rods_in(keys: list[str], strength: float = 1.0):
    """Base mesh with rods inserted only in the named control elements;
    `strength` multiplies the absorption of the rods."""
    mesh = hrr_mesh()
    mats = list(mesh.mats)
    for k in keys:
        i = mesh.tags["index"][k]
        mats[i] = cfe(R("ch11.cfe_burnup_pct"), True,
                      [strength * d for d in R("ch11.rod_dsa")])
    return mesh.with_mats(mats=mats)


# [start: solve]
def solve():
    s = hrr_solution()
    target = -R("hrr_safety11.rods_bol_drho_pct")[0] / 100
    x = brentq(lambda d: model.perturb(s, four_rods(d))["exact"] - target,
               0.02, 0.5, xtol=1e-7)
    stored = R("ch11.rod_dsa")
    allp = model.perturb(s, rods_in([f"cfe{rc}" for rc in find("C")]))
    singles = []
    for rc in find("C"):
        p = model.perturb(s, rods_in([f"cfe{rc}"]))
        # counted from 1 as in fig-ch11-hrr-map: rows from the top
        # (graphite row = row 1), columns from the left
        label = f"row {rc[0] + 1}, col {rc[1] + 1}"
        singles.append((label, p["first"], p["exact"]))
    return s, target, x, stored, allp, singles
# [end: solve]


def pairs(s, singles):
    """(label, distance cm, worth of the pair, pair / sum) of the six pairs."""
    import math
    rcs = find("C")
    out = []
    for i in range(4):
        for j in range(i + 1, 4):
            (x1, y1), (x2, y2) = (lattice_centre(s["mesh"], *rcs[q]) for q in (i, j))
            w = model.perturb(s, rods_in([f"cfe{rcs[i]}", f"cfe{rcs[j]}"]))["exact"]
            side = ("same side" if x1 == x2 else "same row" if y1 == y2 else "diagonal")
            out.append((side, math.hypot(x1 - x2, y1 - y2), w,
                        w / (singles[i][2] + singles[j][2])))
    return sorted(out, key=lambda t: t[1])


def weak(s, f=0.1):
    """together / sum for the four rods with the fraction f of the absorber."""
    keys = [f"cfe{rc}" for rc in find("C")]
    four = model.perturb(s, rods_in(keys, f))["exact"]
    return four, four / sum(model.perturb(s, rods_in([k], f))["exact"] for k in keys)


def main():
    s, target, x, stored, allp, singles = solve()
    r = Report()
    r.kv("k without rods (model)", s["k"], ".5f")
    r.kv("ANL worth of four rods", target, ".4f")
    r.kv("tuned rod dSa2", x, ".4f", "1/cm")
    r.kv("register value (teaching)", stored[1], ".4f", "1/cm")
    r.line()
    r.line("rows counted from the top of the map (graphite row = 1),")
    r.line("columns from the left; the trap is row 4, col 4")
    beta = R("hrr.beta_eff")
    r.line(f"dollars with beta_eff = {beta:.6f} (ANL, LEU)")
    r.table(["rods", "first order", "exact", "first/exact", "exact $"],
            [["all four", allp["first"], allp["exact"], allp["first"] / allp["exact"],
              allp["exact"] / beta]]
            + [[a, b, c, b / c, c / beta] for a, b, c in singles],
            ["s", ".4f", ".4f", ".3f", ".2f"])
    sum1 = sum(c for _, _, c in singles)
    sumf = sum(b for _, b, _ in singles)
    r.line()
    r.kv("sum of single-rod exact worths", sum1, ".4f")
    r.kv("all four together (exact)", allp["exact"], ".4f")
    r.kv("interaction: together / sum", allp["exact"] / sum1, ".3f")
    r.kv("first order: together / sum", allp["first"] / sumf, ".3f")
    r.line()
    r.line("Pairs of rods (distance between the centres)")
    r.table(["pair", "cm", "exact", "pair / sum"], [list(t) for t in pairs(s, singles)],
            ["s", ".1f", ".4f", ".3f"])
    w4, q4 = weak(s)
    r.kv("four rods, a tenth of the absorber: worth", w4, ".4f", "", 44)
    r.kv("four rods, a tenth: together / sum", q4, ".3f", "", 44)
    r.line()
    c0 = cfe(R("ch11.cfe_burnup_pct"))
    c1 = cfe(R("ch11.cfe_burnup_pct"), True)
    for lab, c in (("control element, rod out", c0),
                   ("control element, rod in", c1)):
        L2 = (c.D[1] / c.sa[1]) ** 0.5
        r.kv(lab, f"D2 {c.D[1]:.4f}, Sa2 {c.sa[1]:.4f}, L2 {L2:.3f} cm")
    r.save("companion/ch11/expected/we6_rods.txt")

if __name__ == "__main__":
    main()
