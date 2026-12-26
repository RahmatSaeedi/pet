"""WE 2-1 (A): spatial-resolution budget at the centre of the FOV for F-18,
Ga-68 and Rb-82 (Moses 2011 model, eq-ch02-moses). solve() is the lesson's
scanner (Vision-sized ring); head() is the example: a brain centre chooses
between finer crystals and a narrow head ring (teach02.head_scanner, A-038).
"""
from __future__ import annotations

import inputs
import model
from inputs import data
from homayoun.report import Report, write_csv

NUCS = ["F-18", "Ga-68", "Rb-82"]


# [start: solve]
def solve():
    d_ring = 10.0 * data.reg("pet_scanners.vision_ring_cm")       # mm
    crystal, crystal_big = data.reg("hs1.crystal_mm")
    b = data.reg("hs1.decoding_mm")
    a = data.reg("pet_physics.recon_factor")
    k_m = data.reg("pet_physics.acol_moses_per_D")
    k_s = data.reg("pet_physics.acol_shibuya_per_D")
    out = {}
    for n in NUCS:
        s = inputs.range_fwhm(n)
        base = model.resolution_budget(crystal, s, d_ring, b, a, k_m)
        big = model.resolution_budget(crystal_big, s, d_ring, b, a, k_m)
        shib = model.resolution_budget(crystal, s, d_ring, b, a, k_s)
        out[n] = (base, big["total"], shib["total"])
    floor_check = model.resolution_budget(0.0, inputs.range_fwhm("F-18"),
                                          800.0, 0.0, 1.0, k_m)["total"]
    return d_ring, crystal, crystal_big, out, floor_check
# [end: solve]


def head():
    """{nuclide: [(name, budget), ...]} for four head-scanner options."""
    _, crystal, _, _, _ = solve()
    h = data.reg("teach02.head_scanner")
    wide = 10.0 * data.reg("pet_scanners.vision_ring_cm")
    opts = [("as it is", crystal, wide), ("finer crystal", h["crystal_mm"], wide),
            ("narrow ring", crystal, h["ring_mm"]),
            ("both", h["crystal_mm"], h["ring_mm"])]
    return {n: [(nm, model.resolution_budget(d, inputs.range_fwhm(n), ring))
                for nm, d, ring in opts] for n in NUCS}


def main():
    d_ring, crystal, big, out, floor_check = solve()
    r = Report()
    r.kv("ring diameter D", d_ring, ".0f", "mm")
    r.kv("crystal width d (base / coarse)", f"{crystal:.1f} / {big:.1f}", unit="mm")
    r.line()
    rows = []
    for n, (bud, _, _) in out.items():
        rows.append([n, bud["detector"], bud["range"], bud["acollinearity"],
                     bud["quadrature"], bud["total"]])
    r.table(["nuclide", "d/2", "range", "acol", "quad", "Gamma"], rows,
            ["s", ".2f", ".2f", ".2f", ".2f", ".2f"])
    r.line("all in mm FWHM; Gamma = 1.25 x quadrature sum (centre of FOV)")
    r.line()
    r.table(["nuclide", "Gamma d=4.0", "Gamma Shibuya", "range share %"],
            [[n, t_big, t_sh, 100 * bud["range"] ** 2 / bud["quadrature"] ** 2]
             for n, (bud, t_big, t_sh) in out.items()],
            ["s", ".2f", ".2f", ".1f"])
    g18 = out["F-18"][0]["total"]
    r.line()
    for n in ("Ga-68", "Rb-82"):
        r.kv(f"Gamma({n}) / Gamma(F-18)", out[n][0]["total"] / g18, ".2f")
    r.kv("check: F-18 range + acol, D = 800 mm", floor_check, ".2f", "mm")
    r.line()
    r.line("Brain centre (WE 2-1): d 3.2 or 2.0 mm, D 886 or 500 mm; Gamma in mm")
    h = head()
    r.table(["option"] + NUCS,
            [[h["F-18"][i][0]] + [h[n][i][1]["total"] for n in NUCS]
             for i in range(4)], ["s", ".2f", ".2f", ".2f"])
    r.line("shares of the squared sum for the narrow ring, %:")
    rows = []
    for n in NUCS:
        b = h[n][2][1]
        rows.append([n] + [100 * b[k] ** 2 / b["quadrature"] ** 2
                           for k in ("detector", "range", "acollinearity")])
    r.table(["nuclide", "crystal", "range", "acol"], rows, ["s"] + [".0f"] * 3)
    r.save("companion/ch02/expected/we1_resolution.txt")

    write_csv("diagrams/data/ch02-resolution.csv",
              ["i", "det", "range", "acol", "total"],
              [[i + 1, b["detector"], b["range"], b["acollinearity"], b["total"]]
               for i, (b, _, _) in enumerate(out.values())])


if __name__ == "__main__":
    main()
