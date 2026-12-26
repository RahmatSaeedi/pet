"""Lesson b-balance: the neutron balance of a water slab with a uniform
source, checked numerically (production = absorption + leakage)."""
from __future__ import annotations

import math

from common import ex, model, moderator
from homayoun.report import Report


# [start: solve]
def solve():
    w = moderator("H2O")
    p = ex("albedo_slab")
    a, s = p["thickness_cm"], p["source_per_cm3_s"]
    mat = {"D": w["D_cm"], "sa": w["sigma_a_cm"], "s": s}
    mesh = model.Mesh("slab", [(a / 2, 600, mat)])   # half slab
    phi = model.solve_fixed_source(mesh, "reflect", "marshak")
    prod = s * a / 2                               # per cm2, half slab
    absd = (mesh.sa * phi * mesh.volumes()).sum()
    leak = model.boundary_current(mesh, phi, "marshak")
    ell = math.sqrt(w["D_cm"] / w["sigma_a_cm"])
    b = a / (2 * ell)
    c = 1 / (math.cosh(b) + 2 * w["D_cm"] / ell * math.sinh(b))
    leak_exact = s * ell * c * math.sinh(b)        # D dphi/dx at a/2
    return dict(prod=prod, absd=absd, leak=leak, leak_exact=leak_exact,
                phi0=phi[0], phi_inf=s / w["sigma_a_cm"], ell=ell)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Water slab 30 cm, uniform source, Marshak vacuum faces")
    r.line("(per cm2 of face, one half of the slab)")
    r.kv("production S a/2", s["prod"], ".5e", "1/(cm2 s)")
    r.kv("absorption (FD)", s["absd"], ".5e", "1/(cm2 s)")
    r.kv("leakage through the face (FD)", s["leak"], ".5e", "1/(cm2 s)")
    r.kv("leakage, analytic", s["leak_exact"], ".5e", "1/(cm2 s)")
    r.kv("balance error (prod - abs - leak)",
         s["prod"] - s["absd"] - s["leak"], ".2e")
    r.kv("leakage fraction", s["leak"] / s["prod"], ".4f")
    r.kv("centre flux / (S/Sigma_a)", s["phi0"] / s["phi_inf"], ".6f")
    r.save("companion/ch07/expected/balance.txt")


if __name__ == "__main__":
    main()
