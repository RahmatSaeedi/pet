"""WE 7-6 (A): where diffusion fails.

Part 1: the LA-13511 one-group bare systems, a few mean free paths in
size, by one-group diffusion (D = 1/(3 Sigma_t), d = 0.7104 lambda_tr)
against the exact transport critical sizes and edge fluxes.
Part 2: a thin cadmium plate in water with a uniform source: plate
absorption by S_N (reference), by diffusion treating Cd as a diffusing
medium, and by diffusion with a black-absorber extrapolated boundary.
Writes diagrams/data/ch07-transport-diffusion.csv."""
from __future__ import annotations

import math

import numpy as np

from common import element, ex, la13511, model, moderator, sn
from homayoun.report import Report, write_csv

GEOM = [("slab", "rc_slab"), ("cylinder", "rc_cylinder"), ("sphere", "rc_sphere")]


# [start: solve]
def diffusion_size(b, geometry):
    """Physical critical size by one-group diffusion (slab: half-thickness)."""
    d = 1.0 / (3.0 * b["sigma_t"])
    s_a = b["sigma_f"] + b["sigma_c"]
    b2 = model.material_buckling(b["nu"] * b["sigma_f"] / s_a, d / s_a)
    dx = model.extrapolation_distance(d)
    if geometry == "slab":
        return model.critical_size("slab", b2) / 2 - dx, math.sqrt(b2)
    return model.critical_size(geometry, b2) - dx, math.sqrt(b2)


def part1():
    rows = []
    for key in ("PUa", "PUb", "Ua"):
        b = la13511(key)
        for geometry, field in GEOM:
            if field not in b:
                continue
            rc = b[field]
            size, bb = diffusion_size(b, geometry)
            rows.append((key, geometry, rc * b["sigma_t"], rc, size,
                         size / rc - 1))
    edge = []
    for key in ("PUb", "Ua"):
        b = la13511(key)
        size, bb = diffusion_size(b, "slab")
        edge.append((key, "slab", b["flux_slab"][-1],
                     math.cos(bb * b["rc_slab"])))
        size, bb = diffusion_size(b, "sphere")
        u = bb * b["rc_sphere"]
        edge.append((key, "sphere", b["flux_sphere"][-1], math.sin(u) / u))
    return rows, edge


def plate_materials():
    w = moderator("H2O")
    cd = element("Cd")
    water = {"st": 1 / (3 * w["D_cm"]), "sa": w["sigma_a_cm"]}
    water["ss"] = water["st"] - water["sa"]
    cad = {"sa": cd["N"] * cd["sigma_a"], "ss": cd["N"] * cd["sigma_s"]}
    cad["st"] = cad["sa"] + cad["ss"]
    return water, cad


def part2():
    p = ex("absorber_plate")
    half_p, wid = p["plate_cm"] / 2, p["half_width_cm"]
    s = p["source_per_cm3_s"]
    water, cad = plate_materials()
    wsrc = {"st": water["st"], "ss": water["ss"], "s": s}
    sl = sn.Slab([(half_p, 60, {"st": cad["st"], "ss": cad["ss"]}),
                  (wid, 800, wsrc)], 16)
    phi_sn = sl.fixed_source("reflect")
    in_cd = sl.x < half_p
    a_sn = ((sl.st - sl.ss) * phi_sn * sl.h)[in_cd].sum()
    dw = 1 / (3 * water["st"])
    wmat = {"D": dw, "sa": water["sa"], "s": s}
    cmat = {"D": 1 / (3 * cad["st"]), "sa": cad["sa"]}
    m1 = model.Mesh("slab", [(half_p, 200, cmat), (wid, 2000, wmat)])
    phi1 = model.solve_fixed_source(m1, "reflect", "marshak")
    a_d1 = (m1.sa * phi1 * m1.volumes())[m1.x < half_p].sum()
    dx = model.extrapolation_distance(dw)          # black surface
    m2 = model.Mesh("slab", [(dx, 50, {"D": dw, "sa": water["sa"]}),
                             (wid, 2000, wmat)])
    phi2 = model.solve_fixed_source(m2, "zero", "marshak")
    a_d2 = s * wid - (m2.sa * phi2 * m2.volumes())[m2.x > dx].sum() \
        - model.boundary_current(m2, phi2, "marshak")
    prod = s * wid
    curves = (sl, phi_sn, m1, phi1, m2, phi2, half_p, dx)
    return prod, a_sn, a_d1, a_d2, water, cad, curves


def beside_sheet():
    """The same S_N problem with thin cells next to the sheet: which cells
    are water, distance from the sheet (cm) and scalar flux."""
    p = ex("absorber_plate")
    half_p, wid = p["plate_cm"] / 2, p["half_width_cm"]
    water, cad = plate_materials()
    w = {"st": water["st"], "ss": water["ss"], "s": p["source_per_cm3_s"]}
    sl = sn.Slab([(half_p, 60, {"st": cad["st"], "ss": cad["ss"]}),
                  (0.02, 80, w), (0.48, 240, w), (wid - 0.5, 400, w)], 32)
    return sl.x > half_p, sl.x - half_p, sl.fixed_source("reflect")
# [end: solve]


def main():
    rows, edge = part1()
    prod, a_sn, a_d1, a_d2, water, cad, curves = part2()
    r = Report()
    r.line("1. LA-13511 bare systems: exact rc vs one-group diffusion")
    r.table(["case", "geometry", "rc mfp", "rc cm", "diff cm", "rel err"],
            [list(x) for x in rows], ["s", "s", ".3f", ".4f", ".4f", "+.4f"])
    r.line()
    r.table(["case", "geometry", "phi(rc) exact", "phi(rc) diffusion"],
            [list(x) for x in edge], ["s", "s", ".4f", ".4f"])
    r.line()
    r.line("2. Cd plate 0.1 cm in water (per cm2, half cell), uniform S")
    r.kv("water Sigma_t (1/3D), Sigma_a", f"{water['st']:.4f}, {water['sa']:.4f} 1/cm")
    r.kv("Cd Sigma_t, Sigma_a", f"{cad['st']:.2f}, {cad['sa']:.2f} 1/cm")
    r.kv("Cd half-plate in mfp", cad["st"] * curves[6], ".2f")
    r.kv("Cd D = 1/(3 Sigma_t)", 1 / (3 * cad["st"]), ".4f", "cm")
    r.kv("plate absorption / source, S_N", a_sn / prod, ".5f")
    r.kv("diffusion, Cd as a medium", a_d1 / prod, ".5f")
    r.kv("diffusion, black boundary", a_d2 / prod, ".5f")
    r.kv("error, Cd as a medium", a_d1 / a_sn - 1, "+.4f")
    r.kv("error, black boundary", a_d2 / a_sn - 1, "+.4f")
    sl, phi_sn, m1, phi1, m2, phi2, half_p, dx = curves
    r.line()
    r.line("Water flux beside the sheet, diffusion (black) over S_N")
    out = []
    wet, y_sn, p_sn = beside_sheet()
    for mm in (0.0, 0.5, 1.0, 2.0, 5.0, 10.0):
        y = mm / 10
        out.append([mm, float(np.interp(y + dx, m2.x, phi2)
                              / np.interp(y, y_sn[wet], p_sn[wet])) - 1])
    r.table(["mm from sheet", "error"], out, [".1f", "+.3f"])
    r.save("companion/ch07/expected/we6_failure.txt")
    norm = water["sa"] / 1.0e6
    xs = np.linspace(0.0, 1.0, 101)
    write_csv("diagrams/data/ch07-transport-diffusion.csv",
              ["x", "sn", "dmed", "dblack"],
              [[x, float(np.interp(x, sl.x, phi_sn)) * norm,
                float(np.interp(x, m1.x, phi1)) * norm,
                float(np.interp(x, m2.x - dx + half_p, phi2)) * norm
                if x >= half_p - dx else 0.0] for x in xs])


if __name__ == "__main__":
    main()
