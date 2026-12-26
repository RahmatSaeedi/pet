"""Lesson 11-d: danger coefficients and the production-per-worth merit at
the teaching positions P1 ... P5 of the HRR model (A-206).

d_g = phi_g phi+_g / <phi+, F phi> x c(z0)^2 / int c^2 dz   (1/cm^2):
the reactivity lost per unit absorption strength N sigma_g of a small
sample at the core midplane (eq-ch11-danger). Also in pcm per mol.barn.
The merit M = (reaction rate per atom) / (worth per atom) for a thermal
absorber is phi2 / d2, proportional to 1/phi2+ (eq-ch11-merit).
"""
from __future__ import annotations

from common import model, hrr_solution, axial
from homayoun.report import Report, write_csv
from targets import positions, NA, BARN
from we5_hrr_model import normalise

MOLB = NA * BARN          # cm^2 per (mol x barn)


# [start: solve]
def solve():
    s = hrr_solution()
    H, delta = axial()
    ax = model.axial_factor(H, delta)
    scale, _ = normalise(s)
    rows = []
    for p, (x, y) in positions(s["mesh"]).items():
        ph, pa = model.values_at(s, x, y)
        d1 = model.danger(s, (x, y), 0, ax)
        d2 = model.danger(s, (x, y), 1, ax)
        rows.append({"p": p, "phi1": ph[0] * scale, "phi2": ph[1] * scale,
                     "a1": pa[0], "a2": pa[1], "d1": d1, "d2": d2})
    ref = rows[0]
    for r in rows:
        r["merit"] = (r["phi2"] / r["d2"]) / (ref["phi2"] / ref["d2"])
        r["a2rel"] = r["a2"] / ref["a2"]
        r["a1rel"] = r["a1"] / ref["a1"]
    return ax, rows
# [end: solve]


def main():
    ax, rows = solve()
    r = Report()
    r.kv("axial factor at the midplane", ax, ".5f", "1/cm")
    r.line("Midplane fluxes at 10 MW (n/cm2/s) and importances (P1 = 1):")
    r.table(["pos", "phi1", "phi2", "phi1+", "phi2+"],
            [[t["p"], t["phi1"], t["phi2"], t["a1rel"], t["a2rel"]] for t in rows],
            ["s", ".3e", ".3e", ".3f", ".3f"])
    r.line()
    r.line("Danger coefficients and merit (thermal production per worth):")
    r.table(["pos", "d1 1/cm2", "d2 1/cm2", "d2 pcm/(mol b)", "merit"],
            [[t["p"], t["d1"], t["d2"], t["d2"] * MOLB * 1e5, t["merit"]]
             for t in rows], ["s", ".3e", ".3e", ".3f", ".2f"])
    r.save("companion/ch11/expected/l_danger.txt")
    s = hrr_solution()
    mesh = s["mesh"]
    ff = model.group(s["phi"], mesh, 1) * model.group(s["phia"], mesh, 1)
    ff = ff / ff.max()
    xc, yc = mesh.xc(), mesh.yc()
    write_csv("diagrams/data/ch11-danger-map.csv", ["x", "y", "v"],
              [[xc[i], yc[j], ff[j, i]] for j in range(mesh.ny)
               for i in range(mesh.nx)], ".4g")
    write_csv("diagrams/data/ch11-danger-map-dims.csv", ["nx", "ny"],
              [[mesh.nx, mesh.ny]])


if __name__ == "__main__":
    main()
