"""Lesson e-vacuum: the extrapolation distance from transport. A pure
scatterer 20 mean free paths thick is fed from the left; far from the
faces the S_N flux is linear and extrapolates to zero beyond the vacuum
face at z0 (exact Milne value 0.7104 mfp). Marshak's P1 condition gives
2/3. Writes diagrams/data/ch07-milne-{sn,lines}.csv."""
from __future__ import annotations

import math

import numpy as np

from common import model, sn
from homayoun.report import Report, write_csv

THICK = 20.0


# [start: solve]
def extrapolation(n_cells, n_angles, double=True):
    sl = sn.Slab([(THICK, n_cells, {"st": 1.0, "ss": 1.0})], n_angles,
                 double)
    phi = sl.fixed_source(left=1.0)          # incoming isotropic psi = 1
    far = (sl.x > THICK / 2 - 4) & (sl.x < THICK - 6)
    slope, icpt = np.polyfit(sl.x[far], phi[far], 1)
    z0 = -icpt / slope - THICK               # zero of the asymptote
    return z0, sl, phi, (slope, icpt)


def solve():
    rows = [(n, a, "Gauss", extrapolation(n, a, False)[0])
            for n, a in [(400, 2)]]
    rows += [(n, a, "double", extrapolation(n, a)[0])
             for n, a in [(400, 2), (400, 4), (400, 8), (400, 16),
                          (800, 16)]]
    return rows
# [end: solve]


def main():
    rows = solve()
    z0, sl, phi, (b, a) = extrapolation(800, 16)
    r = Report()
    r.line("Pure scatterer, 20 mfp, vacuum on the right: z0 in mfp")
    r.table(["cells", "S_N", "quadrature", "z0"], [list(x) for x in rows],
            ["d", "d", "s", ".5f"])
    r.kv("exact Milne value (model.MILNE)", model.MILNE, ".5f")
    r.kv("Lamarsh d = 0.71 lambda_tr", 0.71, ".2f")
    r.kv("Marshak (P1) value", 2.0 / 3.0, ".5f")
    edge = phi[-1] / (a + b * sl.x[-1])
    r.kv("S_N flux / asymptote, last cell", edge, ".3f")
    r.kv("the same in the face itself, exact",
         1 / math.sqrt(3) / model.MILNE, ".3f")
    r.line()
    r.line("Diffusion (the asymptote) over S_N, near the face")
    r.table(["mfp from face", "error"],
            [[t, (a + b * (THICK - t))
              / np.interp(THICK - t, sl.x, phi) - 1]
             for t in (0.1, 0.25, 0.5, 1.0, 2.0)], [".2f", "+.3f"])
    r.kv("in the face itself, exact", math.sqrt(3) * model.MILNE - 1, "+.3f")
    r.save("companion/ch07/expected/milne.txt")
    keep = (sl.x > THICK - 4.0) & ((sl.x > THICK - 0.5)
                                  | (np.arange(sl.n) % 4 == 0))
    norm = a + b * THICK                     # asymptote at the face
    write_csv("diagrams/data/ch07-milne-sn.csv", ["x", "sn"],
              [[x - THICK, p / norm] for x, p in
               zip(sl.x[keep], phi[keep])])
    xs = np.linspace(-4.0, 1.0, 51)
    write_csv("diagrams/data/ch07-milne-lines.csv", ["x", "asym", "marshak"],
              [[x, max(0.0, 1 - x / z0), max(0.0, (2 / 3 - x) / z0)]
               for x in xs])

if __name__ == "__main__":
    main()
