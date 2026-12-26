"""Chapter 9 lesson b/d: the HRR fuel meat and the plate cell from the
register. Atom densities of the HEU, MEU and LEU meats are rebuilt from the
benchmark specification (U-235 mass, enrichment, wt% U, meat volume) and
compared with the ANL tables; the slab unit cell is checked against the
grid area per plate."""
from __future__ import annotations

from common import FUELS, LABEL, meat_anl, meat_from_register, reg, v_meat
from common import cell_widths, extra_vf, meat_dims_cm
from homayoun.report import Report


# [start: solve]
def solve():
    rows = []
    for fu in FUELS:
        mine, anl = meat_from_register(fu), meat_anl(fu)
        dev = max(abs(mine[k] / anl[k] - 1) for k in ("N5", "N8", "NAl"))
        rows.append((fu, mine, dev))
    t, w, h = meat_dims_cm()
    n = reg("hrr.plates_standard")
    px, py = (float(v) / 10 for v in reg("hrr.pitch").split("x"))
    cell = sum(cell_widths())                 # half-cell width, cm
    area_cell = 2 * cell * w * n               # 23 slab cells of width w
    vw, va = extra_vf()
    a, c, wat, x = cell_widths()
    water = wat + vw * x                       # water per half cell
    metal = a + c + va * x
    return {"rows": rows, "v_meat": v_meat(), "area_grid": px * py,
            "area_cell": area_cell, "pitch_plate": 2 * (a + c + wat),
            "vm_vf": water / a, "vm_vmetal": water / metal,
            "meat_frac": a / cell}
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.kv("meat volume per standard element", s["v_meat"], ".1f", "cm3")
    r.line()
    r.line("Meat rebuilt from the specification (1e24/cm3), vs ANL tables")
    r.table(["fuel", "N(U-235)", "N(U-238)", "N(Al)", "gU/cm3", "max dev"],
            [[LABEL[f], m["N5"], m["N8"], m["NAl"], m["rho_U"], d]
             for f, m, d in s["rows"]],
            ["s", ".5e", ".5e", ".5e", ".3f", ".1e"])
    r.line()
    r.kv("grid area per element (77 x 81 mm)", s["area_grid"], ".2f", "cm2")
    r.kv("23 slab cells x meat width", s["area_cell"], ".2f", "cm2")
    r.kv("plate pitch (plate + channel)", s["pitch_plate"] * 10, ".2f", "mm")
    r.kv("water / meat volume ratio", s["vm_vf"], ".3f")
    r.kv("water / metal volume ratio", s["vm_vmetal"], ".3f")
    r.kv("meat share of the cell volume", s["meat_frac"], ".4f")
    r.save("companion/ch09/expected/cell.txt")


if __name__ == "__main__":
    main()
