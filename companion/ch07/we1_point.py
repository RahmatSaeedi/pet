"""WE 7-1 (A): a point source of thermal neutrons in an infinite moderator.

Flux at several distances in water, heavy water, beryllium, Lamarsh
graphite and the HRR graphite (1.7 g/cm3), the absorption radii, and the
textbook check against Lamarsh Example 5.6. Writes
diagrams/data/ch07-point-source.csv."""
from __future__ import annotations

import numpy as np

from common import MODERATORS, graphite_hrr, lamarsh_example, model, moderator
from homayoun.report import Report, write_csv

R = [5.0, 15.0, 30.0, 60.0, 100.0]



def media():
    out = [(n, moderator(n)["D_cm"], moderator(n)["L_cm"]) for n in MODERATORS]
    dg, _, lg = graphite_hrr()
    return out + [("C 1.7", dg, lg)]


# [start: solve]
def solve():
    s = lamarsh_example("ex5_6")["S"]              # n/s
    rows = []
    for name, d, ell in media():
        phi = [float(model.point_source_flux(r, s, d, ell)) for r in R]
        beyond = [model.absorbed_beyond(r, ell) for r in (15.0, 60.0)]
        rows.append((name, d, ell, phi, beyond,
                     model.radius_containing(0.99, ell)))
    w = moderator("H2O")
    check = float(model.point_source_flux(lamarsh_example("ex5_6")["r_cm"],
                                          s, w["D_cm"], w["L_cm"]))
    return s, rows, check
# [end: solve]


def main():
    s, rows, check = solve()
    r = Report()
    r.kv("source strength S", s, ".1e", "n/s")
    r.line("Thermal flux phi(r) in 1/(cm2 s)")
    r.table(["medium"] + [f"r={x:g} cm" for x in R],
            [[n] + phi for n, d, ell, phi, *_ in rows], ["s"] + [".3e"] * len(R))
    r.line()
    r.table(["medium", "L cm", "beyond 15", "beyond 60", "r99 cm"],
            [[n, ell, b[0], b[1], r99] for n, d, ell, phi, b, r99 in rows],
            ["s", ".2f", ".4f", ".4f", ".0f"])
    r.line()
    r.kv("Lamarsh Example 5.6 (water, 15 cm)", check, ".3e", "1/(cm2 s)")
    r.kv("printed in the textbook", lamarsh_example("ex5_6")["phi"], ".3e")
    r.line()
    r.line("Near the source: water over graphite (1.7 g/cm3)")
    w = moderator("H2O")
    dg, _, lg = graphite_hrr()
    dw, lw = w["D_cm"], w["L_cm"]
    out = []
    for x in (0.0, 1.0, 2.0, 5.0, 10.0):
        pw = float(model.plane_source_flux(x, 1.0, dw, lw))
        pg = float(model.plane_source_flux(x, 1.0, dg, lg))
        pt = dg / dw * np.exp(-x / lw + x / lg)
        out.append([x, float(pt), pw, pg, pg / pw])
    r.table(["cm", "point w/g", "plane w", "plane g", "plane g/w"], out,
            [".0f", ".2f", ".2f", ".2f", ".1f"])
    r.kv("the two point-source curves cross at",
         np.log(dg / dw) / (1 / lw - 1 / lg), ".2f", "cm")
    r.save("companion/ch07/expected/we1_point.txt")
    rr = np.geomspace(1.0, 200.0, 60)
    write_csv("diagrams/data/ch07-point-source.csv",
              ["r", "h2o", "d2o", "be", "c17"],
              [[x] + [float(model.point_source_flux(x, s, d, ell)) * x
                      for name, d, ell in media() if name != "graphite"]
               for x in rr])


if __name__ == "__main__":
    main()
