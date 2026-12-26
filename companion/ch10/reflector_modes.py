"""Lesson d: the two modes of a non-multiplying reflector. kappa1 (fast)
and kappa2 (thermal) decay constants and the thermal amplitude s_r that
the fast mode carries, with the transverse leakage of the slab model.
s_r > 0 (water: kappa2 > kappa1) or s_r < 0 (graphite, Be: kappa2 <
kappa1, thermal neutrons travel farther than the fast neutrons that feed
them); lesson g reads the sign (sec-ch10-g-reflector).
"""
from __future__ import annotations

from slabcase import mats
from common import model
from homayoun.report import Report


# [start: solve]
def solve():
    _, refl = mats()
    rows = []
    for name, r in refl.items():
        k1, k2, sr = model.reflector_params(r)
        rows.append((name, k1, k2, 1 / k1, 1 / k2, sr))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Reflector modes with transverse leakage D B_z^2 (H_ext = 76 cm)")
    r.table(["material", "kappa1", "kappa2", "1/kappa1 cm", "1/kappa2 cm",
             "s_r"],
            [list(x) for x in rows],
            ["s", ".5f", ".5f", ".2f", ".2f", ".4f"])
    r.save("companion/ch10/expected/reflector_modes.txt")


if __name__ == "__main__":
    main()
