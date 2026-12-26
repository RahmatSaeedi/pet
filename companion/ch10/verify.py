"""Section v: verification of the finite-volume solver against three
analytic solutions, on the meshes of A-182:
  (a) two-group bare cylinder (eq-ch10-kbare);
  (b) two-group reflected slab of WE 10-1 (4x4 determinant);
  (c) one-group reflected cylinder (Bessel J0 in the core, I0/K0 in the
      reflector), with one-group constants made from the thermal group of
      the fuel and of water (for verification only).
Errors |k_FV - k_exact| and the observed order on the three finest meshes.
"""
from __future__ import annotations

import math

from scipy.optimize import brentq
from scipy.special import i0, i1, j0, j1, k0, k1

from slabcase import mats, thickness, test_halfwidth
from common import bz2, data, fuel, height_ext, model, water
from homayoun.report import Report, write_csv


def one_group_mats():
    f, w = fuel("bu0"), water()
    core = model.Mat("1g core", f.D2, 1.0, f.Sa2, 1.0, 0.0, f.nSf2, 0.0)
    refl = model.Mat("1g water", w.D2, 1.0, w.Sa2, 1.0, 0.0)
    return core, refl


def k_one_group_cyl(core, refl, rad, t):
    """Exact one-group k of a reflected cylinder (no axial leakage)."""
    kap = math.sqrt(refl.Sa1 / refl.D1)
    ro = rad + t
    num = i1(kap * rad) * k0(kap * ro) + k1(kap * rad) * i0(kap * ro)
    den = i0(kap * rad) * k0(kap * ro) - k0(kap * rad) * i0(kap * ro)
    right = refl.D1 * kap * num / den

    def g(k):
        b = math.sqrt((core.nSf1 / k - core.Sa1) / core.D1)
        return -core.D1 * b * j1(b * rad) / j0(b * rad) - right
    kmax = core.nSf1 / core.Sa1 * (1 - 1e-12)
    # fundamental: B R between 0 and j0 zero
    kmin = core.nSf1 / (core.Sa1 + core.D1 * (model.J0_ZERO / rad) ** 2) * (1 + 1e-9)
    return brentq(g, kmin, kmax, xtol=1e-14)


# [start: solve]
def solve():
    tol = 1e-11
    hs = data.reg("ch10.mesh_cm")
    f0 = fuel("bu0")
    rad = data.reg("hrr.fuel_trap_radius_cm")
    k_a = model.k_bare(f0, model.cylinder_buckling(rad, height_ext()))
    fs, refl = mats()
    a, t = test_halfwidth(), thickness()
    k_b = model.slab_k(fs, refl["water"], a, t)
    c1, r1 = one_group_mats()
    k_c = k_one_group_cyl(c1, r1, rad, t)
    rows = []
    for h in hs:
        ka = model.fd_solve([(f0, rad)], "cyl", h, bz2(), "zero", tol).k
        kb = model.fd_solve([(fs, a), (refl["water"], t)], "slab", h, 0.0,
                            "zero", tol).k
        kc = model.fd_solve([(c1, rad), (r1, t)], "cyl", h, 0.0, "zero", tol).k
        rows.append((h, ka - k_a, kb - k_b, kc - k_c))
    orders = [model.richardson_order(*(k_ex + e for e in col[-3:]))
              for k_ex, col in ((k_a, [x[1] for x in rows]),
                                (k_b, [x[2] for x in rows]),
                                (k_c, [x[3] for x in rows]))]
    return (k_a, k_b, k_c), rows, orders
# [end: solve]


def main():
    ks, rows, orders = solve()
    r = Report()
    r.line("Exact k: (a) bare cylinder, (b) reflected slab, (c) 1-group")
    r.line("reflected cylinder")
    r.kv("(a) two-group bare cylinder", ks[0], ".8f")
    r.kv("(b) two-group reflected slab", ks[1], ".8f")
    r.kv("(c) one-group reflected cylinder", ks[2], ".8f")
    r.line()
    r.table(["h cm", "err (a)", "err (b)", "err (c)"],
            [[h, f"{a:+.2e}", f"{b:+.2e}", f"{c:+.2e}"] for h, a, b, c in rows],
            [".4f", "s", "s", "s"])
    r.line()
    r.line("observed order (three finest meshes): "
           + ", ".join(f"{o:.2f}" for o in orders))
    r.save("companion/ch10/expected/verify.txt")
    write_csv("diagrams/data/ch10-mesh.csv", ["h", "ea", "eb", "ec"],
              [[h, abs(a), abs(b), abs(c)] for h, a, b, c in rows])


if __name__ == "__main__":
    main()
