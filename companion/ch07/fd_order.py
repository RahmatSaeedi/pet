"""Lesson i-convergence: second-order convergence of the cell-centred FD solver
on a water slab with a uniform source (exact solutions for both vacuum
conditions). Writes diagrams/data/ch07-fd-convergence.csv."""
from __future__ import annotations

import math

import numpy as np

from common import ex, model, moderator
from homayoun.report import Report, write_csv

CELLS = [5, 10, 20, 40, 80, 160, 320]


def exact(x, s, d, sa, half, bc):
    ell = math.sqrt(d / sa)
    b = half / ell
    if bc == "zero":
        c = 1.0 / math.cosh(b)
    else:                                    # Marshak: J = phi/2 at x = half
        c = 1.0 / (math.cosh(b) + 2 * d / ell * math.sinh(b))
    return s / sa * (1 - c * np.cosh(x / ell))


# [start: solve]
def solve():
    w = moderator("H2O")
    p = ex("albedo_slab")
    half, s = p["thickness_cm"] / 2, p["source_per_cm3_s"]
    mat = {"D": w["D_cm"], "sa": w["sigma_a_cm"], "s": s}
    out = {}
    for bc in ("zero", "marshak"):
        rows = []
        for n in CELLS:
            mesh = model.Mesh("slab", [(half, n, mat)])
            phi = model.solve_fixed_source(mesh, "reflect", bc)
            ref = exact(mesh.x, s, w["D_cm"], w["sigma_a_cm"], half, bc)
            err = np.max(np.abs(phi - ref)) / (s / w["sigma_a_cm"])
            rows.append((n, half / n, err))
        out[bc] = rows
    return out
# [end: solve]


def main():
    out = solve()
    r = Report()
    r.line("Water half-slab 15 cm, uniform source; max |error| / (S/Sa)")
    r.table(["cells", "h cm", "err phi=0", "err Marshak"],
            [[a[0], a[1], a[2], b[2]] for a, b in zip(out["zero"], out["marshak"])],
            ["d", ".4f", ".3e", ".3e"])
    for bc in out:
        h = [x[1] for x in out[bc][2:]]
        e = [x[2] for x in out[bc][2:]]
        r.kv(f"observed order ({bc}, 20+ cells)", model.order_of_accuracy(h, e),
             ".3f")
    r.save("companion/ch07/expected/fd_order.txt")
    write_csv("diagrams/data/ch07-fd-convergence.csv", ["h", "zero", "marshak"],
              [[a[1], a[2], b[2]] for a, b in zip(out["zero"], out["marshak"])])


if __name__ == "__main__":
    main()
