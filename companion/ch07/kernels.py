"""Lesson d-kernels: plane- and point-source fluxes in infinite water and
graphite (Lamarsh Table 5.2), and the radius that holds 90 % and 99 % of
the absorptions of a point source."""
from __future__ import annotations

from common import MODERATORS, model, moderator
from homayoun.report import Report

R = [1.0, 5.0, 10.0, 30.0, 100.0]


# [start: solve]
def solve():
    rows = []
    for name in MODERATORS:
        m = moderator(name)
        d = m["D_cm"]
        ell = (d / m["sigma_a_cm"]) ** 0.5      # sqrt(D/Sa), not printed L
        pt = [model.point_source_flux(r, 1.0, d, ell) for r in R]
        r90 = model.radius_containing(0.90, ell)
        r99 = model.radius_containing(0.99, ell)
        rows.append((name, ell, pt, r90, r99))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Point source S = 1 n/s: phi(r) in 1/(cm2 s)")
    r.table(["medium", "L cm"] + [f"r={x:g}" for x in R],
            [[n, ell] + pt for n, ell, pt, *_ in rows],
            ["s", ".3g"] + [".2e"] * len(R))
    r.line()
    r.line("Radius holding a fraction of the absorptions")
    r.table(["medium", "r90 cm", "r99 cm", "r90/L", "r99/L"],
            [[n, a, b, a / ell, b / ell] for n, ell, _, a, b in rows],
            ["s", ".1f", ".1f", ".3f", ".3f"])
    r.save("companion/ch07/expected/kernels.txt")


if __name__ == "__main__":
    main()
