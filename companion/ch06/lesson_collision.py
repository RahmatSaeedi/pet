"""Lesson f-slowing: collision density per unit lethargy in an infinite,
non-absorbing medium of H-1 or carbon (A-106 histories and seed) from a
2 MeV source (A-107); far below the source it is flat at 1/xi per source
neutron, which is the 1/E flux phi(E) = q / (xi Sigma_s E)."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    e1 = inp.reg("slowing06.E_source_eV")
    e2 = inp.reg("slowing06.E_thermal_eV")
    n = int(inp.reg("slowing06.mc_histories"))
    seed = int(inp.reg("slowing06.mc_seed"))
    edges = np.linspace(0.0, math.log(e1 / e2), 37)       # 0.5-lethargy bins
    out = {}
    for nuc in ("H-1", "C"):
        a = 1.0 if nuc == "H-1" else inp.awr_of(nuc)
        dens = m.collisions_per_lethargy_mc(a, e1, e2, n, seed, edges)
        out[nuc] = dict(a=a, xi=m.xi(a), dens=dens)
    return e1, e2, n, edges, out
# [end: solve]


def main():
    e1, e2, n, edges, out = solve()
    r = Report()
    r.line(f"Collisions per unit lethargy per source neutron, {n} histories")
    r.line(f"source {e1:.0e} eV, stop at {e2:g} eV (no absorption)")
    r.line()
    mid = 0.5 * (edges[1:] + edges[:-1])
    pick = [0, 1, 2, 4, 8, 16, 24, 32, 35]
    r.table(["u", "E eV", "H-1", "C"],
            [[mid[i], e1 * math.exp(-mid[i]), out["H-1"]["dens"][i],
              out["C"]["dens"][i]] for i in pick],
            [".2f", ".3e", ".4f", ".3f"])
    r.kv("1/xi for H-1 (A = 1)", 1 / out["H-1"]["xi"], ".4f")
    r.kv("1/xi for carbon", 1 / out["C"]["xi"], ".3f")
    far = slice(8, 36)
    r.kv("mean of bins u > 4, H-1", float(out["H-1"]["dens"][far].mean()), ".4f")
    r.kv("mean of bins u > 4, carbon", float(out["C"]["dens"][far].mean()), ".3f")
    r.save("companion/ch06/expected/lesson_collision.txt")
    write_csv("diagrams/data/ch06-collision.csv", ["u", "h", "c"],
              [[a, b * out["H-1"]["xi"], c * out["C"]["xi"]] for a, b, c in
               zip(mid, out["H-1"]["dens"], out["C"]["dens"])], ".5g")


if __name__ == "__main__":
    main()
